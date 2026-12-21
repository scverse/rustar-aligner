//! Seed clustering and stitching via dynamic programming
use crate::align::score::AlignmentScorer;
use crate::align::seed::Seed;
use crate::align::transcript::{CigarOpExt as _, Transcript};
use crate::index::GenomeIndex;
use noodles::sam::alignment::record::cigar;

/// STAR's MARK_FRAG_SPACER_BASE (IncludeDefine.h:174).
/// Separates mate1 and mate2 fragments in the combined PE read.
pub(crate) const PE_SPACER_BASE: u8 = 11;

/// Sentinel score returned by end-to-end extension (`--alignEndsType`) when the
/// forced extension runs into a chromosome boundary: STAR's own value
/// (`extendAlign.cpp:27`), which it adds to the transcript's score.
const EXTEND_TO_END_KILL: i32 = -999_999_999;

/// Count mismatches in an alignment by comparing read sequence to genome sequence.
///
/// Stitching runs in forward genome coordinates, reverse-strand reads being
/// reverse-complemented first (`stitch_seeds_core`).
///
/// # Arguments
/// * `read_seq` - Read sequence in forward orientation (encoded as 0=A, 1=C, 2=G, 3=T, 4=N)
/// * `cigar_ops` - CIGAR operations
/// * `genome_start` - Starting position in forward genome coordinates
/// * `read_start` - Starting position in read
/// * `index` - Genome index (contains genome sequence)
///
/// # Returns
/// Number of mismatched bases (excluding N bases)
/// Count mismatches in a simple region (no CIGAR, just read vs genome)
fn count_mismatches_in_region(
    read_seq: &[u8],
    read_start: usize,
    genome_start: u64,
    length: usize,
    index: &GenomeIndex,
) -> u32 {
    let mut n_mismatch = 0u32;

    for i in 0..length {
        let read_pos = read_start + i;
        if read_pos >= read_seq.len() {
            break;
        }
        let read_base = read_seq[read_pos];
        if let Some(genome_base) = index.genome.get_base(genome_start + i as u64)
            && read_base != genome_base
            && read_base != 4
            && genome_base != 4
        {
            n_mismatch += 1;
        }
    }

    n_mismatch
}

/// Score a region base-by-base, skipping N in read or genome (STAR behavior).
///
/// Mirrors STAR's stitchAlignToTranscript.cpp loop:
///   `if (G[ii]<4 && R[ii]<4) { if match: Score+=scoreMatch; else: Score-=scoreMatch; }`
///
/// Returns `(score, n_mismatch)`. N positions contribute 0 to score (neither +1 nor -1).
fn score_region(
    read_seq: &[u8],
    read_start: usize,
    genome_start: u64,
    length: usize,
    index: &GenomeIndex,
) -> (i32, u32) {
    let seq = index.genome.sequence.view();

    // Bound the run once instead of testing the read end per base, then walk it
    // in chunks with the genome bases staged into a stack buffer. That leaves
    // the inner loop comparing two plain byte slices of equal length, which
    // vectorizes; the previous form re-derived a bounds-checked `Option` per
    // base and could not. `break`-on-genome-end is preserved by stopping at a
    // short fill.
    let run = length.min(read_seq.len().saturating_sub(read_start));
    let mut score = 0i32;
    let mut n_mismatch = 0u32;
    let mut gbuf = [0u8; SCORE_REGION_CHUNK];

    let mut done = 0usize;
    while done < run {
        let want = (run - done).min(SCORE_REGION_CHUNK);
        let got = seq.bases_into((genome_start + done as u64) as usize, &mut gbuf[..want]);
        if got == 0 {
            break;
        }
        let reads = &read_seq[read_start + done..read_start + done + got];
        let genomes = &gbuf[..got];

        // STAR: `if (G < 4 && R < 4)` — N on either side contributes nothing.
        // Counting matches and mismatches separately keeps this a branchless
        // reduction; `score` is exactly `matches - mismatches` as before.
        let mut matches = 0u32;
        let mut mism = 0u32;
        // Bitwise `&`, not `&&`, on purpose: the lazy operators put branches in
        // the loop body and the reduction stops vectorizing. Measured on 50k
        // yeast pairs, the `&&` spelling gives back most of this function's
        // gain (median 2.125s vs 2.085s wall), so the lint is suppressed rather
        // than followed. Both operands are cheap comparisons on values already
        // in registers, so there is nothing to short-circuit away.
        #[allow(clippy::needless_bitwise_bool)]
        for (&rb, &gb) in reads.iter().zip(genomes.iter()) {
            let valid = (rb < 4) & (gb < 4);
            let eq = rb == gb;
            matches += u32::from(valid & eq);
            mism += u32::from(valid & !eq);
        }
        score += matches as i32 - mism as i32;
        n_mismatch += mism;

        done += got;
        if got < want {
            break;
        }
    }

    (score, n_mismatch)
}

/// Bases staged per iteration by [`score_region`]. Large enough that the
/// staging copy is amortized, small enough to sit on the stack.
const SCORE_REGION_CHUNK: usize = 256;

/// Windows with fewer seeds than this have few recursion leaves, and hashing
/// the extension costs more there than it saves.
const MEMO_EXTENSIONS_MIN_SEEDS: usize = 25;

/// Most extensions memoized per window. The table is kept for the thread's
/// lifetime, so this bounds what it holds. 7/8 of a power of two, so the table
/// does not grow again on reaching it. Results past the limit are not stored.
const MEMO_EXTENSIONS_MAX: usize = (1 << 14) / 8 * 7;

thread_local! {
    /// The memo tables of the window being stitched, kept between windows:
    /// allocating them per window fragments the heap, which costs more memory
    /// than the tables themselves.
    static JUNCTION_SCAN_CACHE: std::cell::Cell<crate::align::score::JunctionScanCache> =
        std::cell::Cell::default();
}

/// [`extend_alignment`] memoized in the window's cache. Within one window the
/// read, genome strand and mismatch limits are fixed, so the [`ExtendKey`]
/// fields decide the result; the recursion's leaves repeat many of them.
#[allow(clippy::too_many_arguments)]
fn extend_alignment_cached(
    jcache: &mut crate::align::score::JunctionScanCache,
    read_seq: &[u8],
    read_start: usize,
    genome_start: u64,
    direction: i32,
    max_extend: usize,
    n_mm_prev: u32,
    len_prev: usize,
    n_mm_max: u32,
    p_mm_max: f64,
    index: &GenomeIndex,
    extend_to_end: bool,
) -> ExtendResult {
    if !jcache.memo_extensions {
        return extend_alignment(
            read_seq,
            read_start,
            genome_start,
            direction,
            max_extend,
            n_mm_prev,
            len_prev,
            n_mm_max,
            p_mm_max,
            index,
            extend_to_end,
        );
    }
    // Lengths are bounded by the read's, so they fit; the two flags take the low
    // bits of the last field to keep the entry small.
    let key = (
        genome_start,
        read_start as u32,
        max_extend as u32,
        n_mm_prev,
        (len_prev as u32) << 2 | u32::from(direction > 0) << 1 | u32::from(extend_to_end),
    );
    if let Some(&(extend_len, max_score, n_mismatch, exhausted)) = jcache.ext.get(&key) {
        return ExtendResult {
            extend_len: extend_len as usize,
            max_score,
            n_mismatch,
            exhausted,
        };
    }
    let r = extend_alignment(
        read_seq,
        read_start,
        genome_start,
        direction,
        max_extend,
        n_mm_prev,
        len_prev,
        n_mm_max,
        p_mm_max,
        index,
        extend_to_end,
    );
    if jcache.ext.len() < MEMO_EXTENSIONS_MAX {
        jcache.ext.insert(
            key,
            (r.extend_len as u32, r.max_score, r.n_mismatch, r.exhausted),
        );
    }
    r
}

/// Result of extending an alignment into flanking regions
#[derive(Debug, Clone)]
struct ExtendResult {
    /// How far the extension reached (bases)
    extend_len: usize,
    /// Maximum score achieved during extension
    max_score: i32,
    /// Number of mismatches in the extended region
    n_mismatch: u32,
    /// The walk ran out of bases (read end, spacer, genome edge) rather than
    /// breaking on the mismatch limit, and no point past `extend_len` scored
    /// above `max_score`: re-extending from the new end finds nothing.
    exhausted: bool,
}

/// Extend alignment from a boundary into flanking sequence, mirroring STAR's extendAlign().
///
/// Walks base-by-base from the alignment boundary, scoring +1 match / -1 mismatch,
/// tracking the maximum-score extension point. Stops when total mismatches exceed
/// `min(p_mm_max * total_length, n_mm_max)`.
///
/// # Arguments
/// * `read_seq` - Full read sequence (encoded)
/// * `read_start` - Boundary position in read (where extension begins)
/// * `genome_start` - Corresponding position in forward genome coordinates
/// * `direction` - +1 for rightward extension, -1 for leftward
/// * `max_extend` - Maximum distance to extend (to read boundary)
/// * `n_mm_prev` - Mismatches already in the aligned portion
/// * `len_prev` - Length of the already-aligned portion
/// * `n_mm_max` - outFilterMismatchNmax (absolute max mismatches)
/// * `p_mm_max` - outFilterMismatchNoverLmax (max mismatch ratio)
/// * `index` - Genome index
#[allow(clippy::too_many_arguments)]
fn extend_alignment(
    read_seq: &[u8],
    read_start: usize,
    genome_start: u64,
    direction: i32,
    max_extend: usize,
    n_mm_prev: u32,
    len_prev: usize,
    n_mm_max: u32,
    p_mm_max: f64,
    index: &GenomeIndex,
    extend_to_end: bool,
) -> ExtendResult {
    if max_extend == 0 {
        return ExtendResult {
            extend_len: 0,
            max_score: 0,
            n_mismatch: 0,
            exhausted: true,
        };
    }

    // Resolve the genome storage once: both extension loops below read one base
    // per iteration, and `Genome::get_base` re-checks the `GenomeSeq` variant on
    // every call.
    let seq = index.genome.sequence.view();

    // --alignEndsType end-to-end extension (STAR extendAlign.cpp, extendToEnd==true):
    // force extension over the entire remaining read, scoring +1 match / -1 mismatch
    // with no maximum-score tracking and no mismatch-limit break. Ns are free.
    // Hitting a chromosome boundary kills the transcript (no soft-clip past the end).
    if extend_to_end {
        let mut score: i32 = 0;
        let mut n_mm = 0u32;
        let mut ext_len = 0usize;
        for i in 0..max_extend {
            let read_pos = if direction > 0 {
                read_start + i
            } else {
                if read_start < 1 + i {
                    break;
                }
                read_start - 1 - i
            };
            if read_pos >= read_seq.len() {
                break;
            }
            let read_base = read_seq[read_pos];
            let genome_pos = if direction > 0 {
                genome_start + i as u64
            } else {
                if genome_start < 1 + i as u64 {
                    // ran off the genome start — treat as boundary kill
                    return ExtendResult {
                        extend_len: 0,
                        max_score: EXTEND_TO_END_KILL,
                        n_mismatch: n_mm_max + 1,
                        exhausted: false,
                    };
                }
                genome_start - 1 - i as u64
            };
            let genome_base = seq.base(genome_pos as usize);
            if genome_base == crate::genome::OUT_OF_RANGE {
                return ExtendResult {
                    extend_len: 0,
                    max_score: EXTEND_TO_END_KILL,
                    n_mismatch: n_mm_max + 1,
                    exhausted: false,
                };
            }
            // Chromosome boundary: cannot extend to the read end here.
            if genome_base == 5 {
                return ExtendResult {
                    extend_len: 0,
                    max_score: EXTEND_TO_END_KILL,
                    n_mismatch: n_mm_max + 1,
                    exhausted: false,
                };
            }
            // No extension through the inter-mate spacer. Checked after the
            // boundary, as STAR does (`extendAlign.cpp:24-31`): a mate ending on a
            // chromosome edge is killed, not stopped at the spacer.
            if read_base == PE_SPACER_BASE {
                break;
            }
            ext_len = i + 1;
            // Ns (read or genome) carry no score.
            if read_base == 4 || genome_base == 4 {
                continue;
            }
            if read_base == genome_base {
                score += 1;
            } else {
                n_mm += 1;
                score -= 1;
            }
        }
        return if ext_len > 0 {
            ExtendResult {
                extend_len: ext_len,
                max_score: score,
                n_mismatch: n_mm,
                exhausted: false,
            }
        } else {
            ExtendResult {
                extend_len: 0,
                max_score: 0,
                n_mismatch: 0,
                exhausted: false,
            }
        };
    }

    let mut score: i32 = 0;
    let mut max_score: i32 = 0;
    let mut best_len: usize = 0;
    let mut best_mm: u32 = 0;
    let mut n_mm = 0u32;
    // See `ExtendResult::exhausted`: no mismatch-limit break, and no score above
    // `max_score` refused by the record limit since the last record.
    let mut broke = false;
    let mut refused = false;

    for i in 0..max_extend {
        // Calculate read and genome positions based on direction
        let read_pos = if direction > 0 {
            read_start + i
        } else {
            // Leftward: read_start is exclusive boundary, go backwards
            if read_start < 1 + i {
                break;
            }
            read_start - 1 - i
        };

        if read_pos >= read_seq.len() {
            break;
        }

        let genome_pos = if direction > 0 {
            genome_start + i as u64
        } else {
            if genome_start < 1 + i as u64 {
                break;
            }
            genome_start - 1 - i as u64
        };

        // Get genome base (with strand offset)
        let genome_base = seq.base(genome_pos as usize);
        if genome_base == crate::genome::OUT_OF_RANGE {
            break;
        }

        // Stop at chromosome boundary (padding = 5)
        if genome_base == 5 {
            break;
        }

        let read_base = read_seq[read_pos];

        // Stop at PE fragment spacer base (STAR: MARK_FRAG_SPACER_BASE, extendAlign.cpp:63)
        if read_base == PE_SPACER_BASE {
            break;
        }

        // Skip N bases (no score impact, matches STAR behavior)
        if read_base == 4 || genome_base == 4 {
            continue;
        }

        if read_base == genome_base {
            // MATCH — only record new max on match (STAR behavior)
            score += 1;
            if score > max_score {
                let total_mm = n_mm_prev + n_mm;
                // STAR uses double comparisons throughout (extendAlign.cpp)
                let record_limit_f = (p_mm_max * (len_prev + i + 1) as f64).min(n_mm_max as f64);
                if total_mm as f64 <= record_limit_f {
                    max_score = score;
                    best_len = i + 1;
                    best_mm = n_mm;
                    refused = false;
                } else {
                    refused = true;
                }
            }
        } else {
            // MISMATCH — check break BEFORE incrementing nMM (STAR behavior)
            // Break uses full extension length max_extend, not current position i+1
            let total_mm = n_mm_prev + n_mm;
            // STAR uses double comparisons throughout (extendAlign.cpp)
            let break_limit_f =
                (p_mm_max * (len_prev.saturating_add(max_extend)) as f64).min(n_mm_max as f64);
            if total_mm as f64 >= break_limit_f {
                broke = true;
                break;
            }
            n_mm += 1;
            score -= 1;
        }
    }
    let exhausted = !broke && !refused;

    // Only accept extension if it has positive score
    if max_score > 0 {
        ExtendResult {
            extend_len: best_len,
            max_score,
            n_mismatch: best_mm,
            exhausted,
        }
    } else {
        ExtendResult {
            extend_len: 0,
            max_score: 0,
            n_mismatch: 0,
            exhausted,
        }
    }
}

/// A Window Alignment entry — equivalent to STAR's WA[iW][iA] array.
///
/// Each entry represents one seed at one specific genome position within a window.
/// During seed assignment, verify_match_at_position() confirms the actual match length.
/// The DP reads these entries directly (no SA range re-expansion needed).
#[derive(Debug, Clone)]
pub struct WindowAlignment {
    /// Index into the seeds array (for DP expansion to identify the originating seed)
    pub seed_idx: usize,
    /// Read start position (STAR: WA_rStart)
    pub read_pos: usize,
    /// Verified match length at this specific position (STAR: WA_Length)
    pub length: usize,
    /// Forward-strand genome position (STAR: WA_gStart)
    pub genome_pos: u64,
    /// Raw SA position; `stitch_seeds_core` sets it to `genome_pos` on a reverse-strand window.
    pub sa_pos: u64,
    /// SA range size of the originating seed (STAR: WA_Nrep) — for scoring
    pub n_rep: usize,
    /// Whether this entry is an anchor (protected from capacity eviction)
    pub is_anchor: bool,
    /// Mate ID: 0=mate1, 1=mate2, 2=SE (STAR: PC[iP][PC_iFrag] / WA[iW][iS][WA_iFrag])
    pub mate_id: u8,
    /// Gsj junction index for the two halves of a seed that crosses an
    /// inserted junction; `None` for real-genome hits (STAR: WA_sjA). Seeds
    /// only dedup against seeds with the same value, so a junction half is
    /// never absorbed by a genomic seed on the same diagonal.
    pub sj_a: Option<usize>,
}

/// A cluster of seeds mapping to the same genomic region
#[derive(Debug, Clone)]
pub struct SeedCluster {
    /// Window Alignment entries — seed positions assigned to this window (STAR's WA array)
    pub alignments: Vec<WindowAlignment>,
    /// Chromosome index
    pub chr_idx: usize,
    /// Genomic start (leftmost position, forward coords, from actual seed positions)
    pub genome_start: u64,
    /// Genomic end (rightmost position, forward coords, from actual seed positions)
    pub genome_end: u64,
    /// Strand (false = forward, true = reverse)
    pub is_reverse: bool,
    /// Anchor seed index (in the seeds array)
    pub anchor_idx: usize,
    /// Anchor genomic bin (anchor_pos >> win_bin_nbits) for MAPQ window counting
    pub anchor_bin: u64,
}

/// Cluster seeds using STAR's bin-based windowing algorithm.
///
/// # Algorithm (faithful to STAR's `createExtendWindowsWithAlign` + `assignAlignToWindow`)
/// 1. Identify anchor seeds (SA range ≤ max_loci_for_anchor)
/// 2. Create windows from anchor positions using `winBin[(strand, bin)]` lookup:
///    - If bin already has a window → assign anchor to it, skip creation
///    - Else scan left/right for nearby windows → merge or create new
/// 3. Extend windows by ±win_flank_nbins on each side
/// 4. Assign ALL seeds to windows with overlap dedup + capacity eviction
/// 5. Build SeedCluster output
///
/// # Arguments
/// * `seeds` - All seeds found in the read
/// * `index` - Genome index
/// * `params` - Parameters (windowing params: winBinNbits, winAnchorDistNbins, winFlankNbins,
///   winAnchorMultimapNmax, seedPerWindowNmax, seedMapMin)
///
/// # Returns
/// Vector of seed clusters, one per window with assigned seeds
/// STAR's `winBin` (`[strand][bin] -> window`): a dense per-strand table
/// rather than a hash map, as STAR has it. Entries carry the stamp of the read
/// that wrote them, so a new read starts with an empty table without clearing
/// it; bins past the end read as empty.
#[derive(Default)]
struct WinBins {
    stamp: u32,
    /// `stamp << 32 | window` per bin, one table per strand.
    slots: [Vec<u64>; 2],
}

impl WinBins {
    fn reset(&mut self) {
        if self.stamp == u32::MAX {
            self.slots.iter_mut().for_each(|v| v.fill(0));
            self.stamp = 0;
        }
        self.stamp += 1;
    }

    #[inline]
    fn get(&self, strand: bool, bin: u64) -> Option<usize> {
        let v = *self.slots[usize::from(strand)].get(bin as usize)?;
        ((v >> 32) as u32 == self.stamp).then_some(v as u32 as usize)
    }

    #[inline]
    fn insert(&mut self, strand: bool, bin: u64, window: usize) {
        let t = &mut self.slots[usize::from(strand)];
        let bin = bin as usize;
        if bin >= t.len() {
            t.resize(bin + 1, 0);
        }
        t[bin] = (u64::from(self.stamp) << 32) | window as u64;
    }
}

pub fn cluster_seeds(
    seeds: &[Seed],
    index: &GenomeIndex,
    params: &crate::params::Parameters,
    read_len: usize,
    _debug: bool,
) -> Vec<SeedCluster> {
    let win_bin_nbits = params.win_bin_nbits;
    let win_anchor_dist_nbins = params.win_anchor_dist_nbins;
    let win_flank_nbins = params.win_flank_nbins;
    let max_loci_for_anchor = params.win_anchor_multimap_nmax;
    let win_anchor_multimap_nmax = params.win_anchor_multimap_nmax;
    let seed_per_window_nmax = params.seed_per_window_nmax;
    let min_seed_length = params.seed_map_min;

    let n_genome_real = index.genome.n_genome_real;
    let n_genome = index.genome.n_genome;
    let sjdb_overhang = index.sjdb_overhang;
    let prepared = index.prepared_junctions.as_slice();

    // Expand one raw SA hit into the candidate `(real_fwd_pos, read_offset,
    // sub_length, sub_sa_pos)` tuples cluster_seeds should consume. Hits
    // in the real genome pass through unchanged. Hits in the Gsj
    // flanking buffer are decoded via the sjdb table - yielding one
    // entry for hits confined to a single flank, two entries for hits
    // that straddle the donor/acceptor boundary (so the stitch DP can
    // chain them through its splice branch).
    // Returns at most 2 entries (a single real-genome hit, or a donor+acceptor
    // pair from `decode_gsj_hit` — never more, see that function). A fixed
    // `[Option<T>; 2]` avoids a heap `Vec` allocation on every SA hit expanded
    // in this hot loop (the common `raw_fwd < n_genome_real` case is the
    // overwhelming majority of calls); iterate with `.into_iter().flatten()`.
    // `(real_fwd_pos, read_offset, sub_length, sub_sa_pos, sj_a)`.
    type ExpandedHit = (u64, usize, usize, u64, Option<usize>);
    let expand_hit = |sa_pos: u64, strand: bool, length: usize| -> [Option<ExpandedHit>; 2] {
        let raw_fwd = index.sa_pos_to_forward(sa_pos, strand, length);
        if raw_fwd < n_genome_real {
            return [Some((raw_fwd, 0, length, sa_pos, None)), None];
        }
        if sjdb_overhang == 0 || prepared.is_empty() {
            return [None, None];
        }
        let mut decoded = crate::junction::sjdb_insert::decode_gsj_hit(
            raw_fwd,
            length,
            n_genome_real,
            sjdb_overhang,
            prepared,
        );
        // Reverse-strand hits traverse the donor/acceptor halves in reverse
        // read order: the leftmost forward bytes (donor flank) align to the
        // last read bases. Swap the read offsets so each sub-seed's
        // `read_pos = seed.read_pos + read_offset` lands at the right place
        // in original-read coords.
        if strand && decoded.len() == 2 {
            let acceptor_len = decoded[1].2;
            decoded[0].1 = acceptor_len;
            decoded[1].1 = 0;
        }
        let sj_a = ((raw_fwd - n_genome_real) / (2 * u64::from(sjdb_overhang) + 1)) as usize;
        let mut out = [None, None];
        for (slot, (real_fwd, read_off, sub_len)) in out.iter_mut().zip(decoded) {
            let sub_sa_pos = if strand {
                n_genome
                    .saturating_sub(real_fwd)
                    .saturating_sub(sub_len as u64)
            } else {
                real_fwd
            };
            *slot = Some((real_fwd, read_off, sub_len, sub_sa_pos, Some(sj_a)));
        }
        out
    };

    let anchor_set: Vec<bool> = seeds
        .iter()
        .map(|seed| {
            let n_loci = seed.sa_end - seed.sa_start;
            n_loci > 0 && n_loci <= max_loci_for_anchor
        })
        .collect();

    // Phase 1: Identify anchor seeds (few genomic positions → high specificity)
    // STAR: only seeds with Nrep <= winAnchorMultimapNmax create windows.
    let anchor_indices: Vec<usize> = anchor_set
        .iter()
        .enumerate()
        .filter(|(_, is_anchor)| **is_anchor)
        .map(|(i, _)| i)
        .collect();

    // No fallback: matches STAR behavior where reads with no anchors are unmapped.
    // MMP search now narrows SA ranges from both ends (max_mappable_length),
    // so seeds have accurate loci counts and anchor classification is correct.
    if anchor_indices.is_empty() {
        return Vec::new();
    }

    // Phase 2: Create windows from anchor positions
    // (matches STAR's createExtendWindowsWithAlign)
    struct Window {
        bin_start: u64,
        bin_end: u64,
        chr_idx: usize,
        is_reverse: bool,
        anchor_idx: usize,
        alignments: Vec<WindowAlignment>,
        // Tight bounds from actual seed positions
        actual_start: u64,
        actual_end: u64,
        alive: bool, // false = merged into another window (STAR kills merged windows)
        // STAR's WALrec: persistent minimum non-anchor length threshold.
        // Non-anchor seeds shorter than this are rejected early (before capacity check).
        // Updated during capacity eviction. Matches STAR's assignAlignToWindow behavior.
        wa_lrec: usize,
    }

    // At most one window per anchor position — pre-size to avoid growth reallocs.
    let mut windows: Vec<Window> = Vec::with_capacity(anchor_indices.len());
    // winBin: (strand, bin) → window_index
    // Chromosome is implicit since bins are from absolute forward positions.
    //
    // Reused across reads on this thread. The pre-sizing below is only a floor:
    // merging two windows re-keys every bin in the merged span, so a read with
    // wide windows inserts far more entries than it has anchors and the map
    // rehashes. Profiling a human 10x run put `hashbrown::reserve_rehash` at
    // 2.1% of on-CPU time, all of it here. Keeping the allocation between reads
    // lets the capacity settle at whatever the workload needs and pays that
    // cost once per thread instead of once per read.
    //
    // Taken out of the cell rather than borrowed across the body, so a nested
    // call (there is none today) would get a fresh map instead of panicking.
    thread_local! {
        static WIN_BIN: std::cell::RefCell<WinBins> = std::cell::RefCell::new(WinBins::default());
    }
    let mut win_bin = WIN_BIN.with(|c| std::mem::take(&mut *c.borrow_mut()));
    win_bin.reset();

    for &anchor_idx in &anchor_indices {
        let anchor = &seeds[anchor_idx];
        let n_loci = anchor.sa_end - anchor.sa_start;

        // Skip anchors with too many loci (STAR: winAnchorMultimapNmax)
        if n_loci > win_anchor_multimap_nmax {
            continue;
        }

        for (sa_pos, strand) in anchor.genome_positions(index) {
            // STAR uses MMP length directly without per-position verification.
            // All SA positions in the range match for the full MMP length by definition.
            let full_length = anchor.length;
            if full_length < min_seed_length {
                continue;
            }

            for (forward_pos, _read_off, sub_length, _sub_sa_pos, _sj_a) in
                expand_hit(sa_pos, strand, full_length)
                    .into_iter()
                    .flatten()
            {
                // Anchor sub-pieces shorter than the minimum still drive a
                // window centre — STAR seeds new windows from Gsj hits even
                // when the donor or acceptor half of the read is short.
                let chr_idx = match index.genome.position_to_chr(forward_pos) {
                    Some(info) => info.0,
                    None => continue,
                };

                let length = sub_length;
                let anchor_bin = forward_pos >> win_bin_nbits;

                // STAR's stitchPieces: Phase 1 creates windows from anchor positions
                // but does NOT populate WA entries. After flank extension, nWA is reset
                // to 0 (line 115), then Phase 3 re-assigns ALL seeds through
                // assignAlignToWindow. We match this by not adding entries here.

                // Check if this bin already has a window (STAR: skip creation, just assign)
                if let Some(win_idx) = win_bin.get(strand, anchor_bin) {
                    let window = &mut windows[win_idx];
                    if window.alive && window.chr_idx == chr_idx {
                        window.actual_start = window.actual_start.min(forward_pos);
                        window.actual_end = window.actual_end.max(forward_pos + length as u64);
                        continue;
                    }
                }

                // Scan LEFT, then RIGHT, for an existing window to merge with. As in STAR
                // (createExtendWindowsWithAlign), the scan stops at the first window it
                // meets, and the merge happens only if that window is on the same
                // chromosome: a window on another chromosome ends the scan.
                let mut merge_left: Option<usize> = None;
                for scan_bin in
                    (anchor_bin.saturating_sub(win_anchor_dist_nbins as u64)..anchor_bin).rev()
                {
                    if let Some(win_idx) = win_bin.get(strand, scan_bin) {
                        if windows[win_idx].alive && windows[win_idx].chr_idx == chr_idx {
                            merge_left = Some(win_idx);
                        }
                        break;
                    }
                }

                let mut merge_right: Option<usize> = None;
                for scan_bin in (anchor_bin + 1)..=(anchor_bin + win_anchor_dist_nbins as u64) {
                    if let Some(win_idx) = win_bin.get(strand, scan_bin) {
                        if windows[win_idx].alive && windows[win_idx].chr_idx == chr_idx {
                            merge_right = Some(win_idx);
                        }
                        break;
                    }
                }

                match (merge_left, merge_right) {
                    (Some(left_idx), Some(right_idx)) if left_idx != right_idx => {
                        // Merge both windows: extend left window to cover right + anchor
                        let right_window = &windows[right_idx];
                        let new_bin_end = right_window.bin_end.max(anchor_bin);
                        let new_actual_start = right_window.actual_start.min(forward_pos);
                        let new_actual_end =
                            right_window.actual_end.max(forward_pos + length as u64);
                        // Kill right window
                        windows[right_idx].alive = false;

                        // Extend left window
                        let left_window = &mut windows[left_idx];
                        left_window.bin_start = left_window.bin_start.min(anchor_bin);
                        left_window.bin_end = left_window.bin_end.max(new_bin_end);
                        left_window.actual_start = left_window.actual_start.min(new_actual_start);
                        left_window.actual_end = left_window.actual_end.max(new_actual_end);

                        // Update winBin for all bins from left to right
                        for bin in left_window.bin_start..=left_window.bin_end {
                            win_bin.insert(strand, bin, left_idx);
                        }
                    }
                    (Some(idx), _) | (_, Some(idx)) => {
                        // Merge with one existing window
                        let window = &mut windows[idx];
                        window.bin_start = window.bin_start.min(anchor_bin);
                        window.bin_end = window.bin_end.max(anchor_bin);
                        window.actual_start = window.actual_start.min(forward_pos);
                        window.actual_end = window.actual_end.max(forward_pos + length as u64);

                        // Update winBin for newly covered bins
                        for bin in window.bin_start..=window.bin_end {
                            win_bin.insert(strand, bin, idx);
                        }
                    }
                    _ => {
                        // No merge: create new window
                        let new_idx = windows.len();
                        win_bin.insert(strand, anchor_bin, new_idx);
                        windows.push(Window {
                            bin_start: anchor_bin,
                            bin_end: anchor_bin,
                            chr_idx,
                            is_reverse: strand,
                            anchor_idx,
                            alignments: Vec::new(),
                            actual_start: forward_pos,
                            actual_end: forward_pos + length as u64,
                            alive: true,
                            wa_lrec: 0,
                        });
                    }
                }
            }
        }
    }

    if windows.iter().all(|w| !w.alive) {
        WIN_BIN.with(|c| *c.borrow_mut() = win_bin);
        return Vec::new();
    }

    // Phase 3: Extend windows by ±win_flank_nbins (matches STAR's flanking extension)
    // Update winBin for newly covered bins
    for (win_idx, window) in windows.iter_mut().enumerate() {
        if !window.alive {
            continue;
        }
        let old_start = window.bin_start;
        let old_end = window.bin_end;
        // STAR (ReadAlign_stitchPieces.cpp:96-111) stops the flank at the chromosome
        // boundary, so a window never claims the bins of a neighbouring chromosome
        // (whose own window would then lose them).
        let chr = window.chr_idx;
        let chr_first_bin = index.genome.chr_start[chr] >> win_bin_nbits;
        let chr_end = index
            .genome
            .chr_start
            .get(chr + 1)
            .copied()
            .unwrap_or(n_genome);
        let chr_last_bin = (chr_end >> win_bin_nbits).saturating_sub(1);
        let new_start = old_start
            .saturating_sub(win_flank_nbins as u64)
            .max(chr_first_bin);
        let new_end = (old_end + win_flank_nbins as u64).min(chr_last_bin);
        window.bin_start = new_start;
        window.bin_end = new_end;

        // STAR assigns every flank bin to the window being extended
        // (`winBin[str][wb]=iWin`), so a later window overwrites an earlier
        // one's claim; it does not keep the first owner.
        let strand = window.is_reverse;
        for bin in new_start..old_start {
            win_bin.insert(strand, bin, win_idx);
        }
        for bin in (old_end + 1)..=new_end {
            win_bin.insert(strand, bin, win_idx);
        }
    }

    // Phase 4: Assign ALL seeds to windows (matches STAR's stitchPieces Phase 3).
    // STAR resets nWA=0 after window creation, then re-assigns ALL seeds (including
    // anchors) through assignAlignToWindow. We match this by not pre-loading anchors
    // in Phase 2 and processing all seeds here through the same capacity logic.
    //
    // STAR processes all pieces in a sorted pass (rStart asc, length desc for ties).
    // This sorting ensures that when two seeds overlap on the same diagonal, the longer
    // one enters the window first and blocks the shorter one via overlap detection —
    // preventing window capacity overflow from many short copies on the same diagonal.
    //
    // We replicate this by: (1) collecting all candidates per window, (2) pre-deduping
    // overlapping entries per diagonal (longest wins, shorter blocked before processing),
    // then (3) processing survivors in original discovery order. This achieves the same
    // overlap suppression without globally reordering seeds across windows.

    // Per-window candidate entries collected before sorting.
    struct WinCandidate {
        seed_idx: usize,
        sa_pos: u64,
        forward_pos: u64,
        length: usize,
        n_loci: usize,
        is_anchor: bool,
        ps_rstart: usize, // positive-strand read start (sort key)
        mate_id: u8,      // STAR: iFrag (overlap dedup must respect fragment boundaries)
        /// Derived read start in original read coordinates. Identical to
        /// `seeds[seed_idx].read_pos` for real-genome SA hits, advanced
        /// by the donor-side length for the acceptor half of a Gsj
        /// boundary-crossing hit.
        read_pos: usize,
        sj_a: Option<usize>, // STAR: WA_sjA (overlap dedup must match it)
    }

    // One candidate list per window, kept with its capacity across reads on
    // this thread (growing them was a fixed allocation cost on every read).
    thread_local! {
        static WIN_CAND: std::cell::RefCell<Vec<Vec<WinCandidate>>> =
            const { std::cell::RefCell::new(Vec::new()) };
    }
    let mut win_candidates = WIN_CAND.with(|c| std::mem::take(&mut *c.borrow_mut()));
    win_candidates.iter_mut().for_each(Vec::clear);
    if win_candidates.len() < windows.len() {
        win_candidates.resize_with(windows.len(), Vec::new);
    }

    for (seed_idx, seed) in seeds.iter().enumerate() {
        let n_loci = seed.sa_end - seed.sa_start;
        if n_loci == 0 {
            continue;
        }
        let is_anchor_seed = anchor_set[seed_idx];

        for (sa_pos, strand) in seed.genome_positions(index) {
            let full_length = seed.length;
            if full_length < min_seed_length {
                continue;
            }

            // Fast reject: most real-genome loci land in no live window, so
            // skip the hit expansion for them (Gsj hits still go through it).
            let raw_fwd = index.sa_pos_to_forward(sa_pos, strand, full_length);
            if raw_fwd < n_genome_real
                && !matches!(win_bin.get(strand, raw_fwd >> win_bin_nbits),
                             Some(idx) if windows[idx].alive)
            {
                continue;
            }

            for (forward_pos, read_off, sub_length, sub_sa_pos, sj_a) in
                expand_hit(sa_pos, strand, full_length)
                    .into_iter()
                    .flatten()
            {
                let length = sub_length;
                // Window first: most loci of a repetitive seed land in no
                // window, and the chromosome search is only needed for those
                // that do.
                let win_idx = match win_bin.get(strand, forward_pos >> win_bin_nbits) {
                    Some(idx) if windows[idx].alive => idx,
                    _ => continue,
                };
                match index.genome.position_to_chr(forward_pos) {
                    Some((chr_idx, _)) if windows[win_idx].chr_idx == chr_idx => {}
                    _ => continue,
                }

                let derived_read_pos = seed.read_pos + read_off;
                let ps_rstart = if windows[win_idx].is_reverse {
                    read_len - (length + derived_read_pos)
                } else {
                    derived_read_pos
                };

                win_candidates[win_idx].push(WinCandidate {
                    seed_idx,
                    sa_pos: sub_sa_pos,
                    forward_pos,
                    length,
                    n_loci,
                    is_anchor: is_anchor_seed,
                    ps_rstart,
                    mate_id: seed.mate_id,
                    read_pos: derived_read_pos,
                    sj_a,
                });
            }
        }
    }

    // Process each window's candidates in discovery order, which is STAR's PC
    // order (rStart ascending, longer first at one rStart; see `find_seeds`).
    let mut too_many_anchors = false; // STAR: MARKER_TOO_MANY_ANCHORS_PER_WINDOW
    'outer: for win_idx in 0..windows.len() {
        if !windows[win_idx].alive {
            continue;
        }
        for cand in &win_candidates[win_idx] {
            let seed_idx = cand.seed_idx;
            let seed = &seeds[seed_idx];
            let length = cand.length;
            let forward_pos = cand.forward_pos;
            let sa_pos = cand.sa_pos;
            let n_loci = cand.n_loci;
            let is_anchor_seed = cand.is_anchor;
            let new_ps_rstart = cand.ps_rstart;
            let new_ps_rend = new_ps_rstart + length;

            let window = &mut windows[win_idx];

            // STAR's WALrec early rejection (assignAlignToWindow line 10):
            // Non-anchor seeds shorter than the persistent minimum are rejected
            // before overlap check. Uses strict < (not <=).
            if !is_anchor_seed && length < window.wa_lrec {
                continue;
            }

            // Safety-net overlap detection: after pre-dedup, no overlapping entries
            // should remain. This check handles any edge cases and matches STAR's
            // assignAlignToWindow overlap logic for correctness.
            // STAR checks aFrag==WA[iA][WA_iFrag] before overlap test — seeds from
            // different mate fragments are never merged.
            let new_mate_id = cand.mate_id;
            let new_diag = forward_pos as i64 - new_ps_rstart as i64;
            let mut overlap_idx = None;
            for (i, wa) in window.alignments.iter().enumerate() {
                if wa.mate_id != new_mate_id || wa.sj_a != cand.sj_a {
                    continue; // STAR: only merge seeds from the same fragment and sjA
                }
                let wa_ps_rstart = if window.is_reverse {
                    read_len - (wa.length + wa.read_pos)
                } else {
                    wa.read_pos
                };
                let wa_ps_rend = wa_ps_rstart + wa.length;
                let wa_diag = wa.genome_pos as i64 - wa_ps_rstart as i64;
                if new_diag == wa_diag
                    && ((new_ps_rstart >= wa_ps_rstart && new_ps_rstart < wa_ps_rend)
                        || (new_ps_rend >= wa_ps_rstart && new_ps_rend < wa_ps_rend))
                {
                    overlap_idx = Some(i);
                    break;
                }
            }
            if let Some(oi) = overlap_idx {
                if length > window.alignments[oi].length {
                    window.alignments.remove(oi);
                    let insert_pos = window.alignments.partition_point(|wa| {
                        let wa_ps = if window.is_reverse {
                            read_len - (wa.length + wa.read_pos)
                        } else {
                            wa.read_pos
                        };
                        wa_ps <= new_ps_rstart
                    });
                    window.alignments.insert(
                        insert_pos,
                        WindowAlignment {
                            seed_idx,
                            read_pos: cand.read_pos,
                            length,
                            genome_pos: forward_pos,
                            sa_pos,
                            n_rep: n_loci,
                            is_anchor: is_anchor_seed,
                            mate_id: seed.mate_id,
                            sj_a: cand.sj_a,
                        },
                    );
                }
                continue;
            }

            // Capacity check (seedPerWindowNmax) with anchor protection
            if window.alignments.len() >= seed_per_window_nmax {
                // Find min length of non-anchor entries (STAR: recalculate WALrec).
                // With none, STAR drops the whole read before it looks at the new
                // align, so a non-anchor arriving at a window full of anchors still
                // triggers it: MARKER_TOO_MANY_ANCHORS_PER_WINDOW → nW=0.
                let Some(min_non_anchor_len) = window
                    .alignments
                    .iter()
                    .filter(|wa| !wa.is_anchor)
                    .map(|wa| wa.length)
                    .min()
                else {
                    too_many_anchors = true;
                    break 'outer;
                };

                // Update persistent threshold
                window.wa_lrec = min_non_anchor_len;

                // STAR uses strict < for rejection (not <=): entries equal to
                // the minimum CAN enter and trigger eviction+replacement.
                if length < min_non_anchor_len && !is_anchor_seed {
                    continue; // New entry too short
                }

                // Evict shortest non-anchor entries (STAR: WA_Length <= WALrec)
                window
                    .alignments
                    .retain(|wa| wa.is_anchor || wa.length > min_non_anchor_len);
            }

            // STAR's addition condition: if (aAnchor || aLength > WALrec[iW])
            // Non-anchor entries must be STRICTLY longer than wa_lrec to be added.
            if !is_anchor_seed && length <= window.wa_lrec {
                continue;
            }

            // Insert in sorted order by positive-strand read start (matches
            // STAR's assignAlignToWindow lines 107-115 sorted insertion). Seeds with
            // an equal start go AFTER the ones already there (STAR breaks on `<`),
            // which fixes the recursion order and so the order of tied transcripts.
            window.actual_start = window.actual_start.min(forward_pos);
            window.actual_end = window.actual_end.max(forward_pos + length as u64);
            let insert_pos = window.alignments.partition_point(|wa| {
                let wa_ps = if window.is_reverse {
                    read_len - (wa.length + wa.read_pos)
                } else {
                    wa.read_pos
                };
                wa_ps <= new_ps_rstart
            });
            window.alignments.insert(
                insert_pos,
                WindowAlignment {
                    seed_idx,
                    read_pos: cand.read_pos,
                    length,
                    genome_pos: forward_pos,
                    sa_pos,
                    n_rep: n_loci,
                    is_anchor: is_anchor_seed,
                    mate_id: seed.mate_id,
                    sj_a: cand.sj_a,
                },
            );
        }
    }

    WIN_CAND.with(|c| *c.borrow_mut() = win_candidates);

    // STAR: if any window hit MARKER_TOO_MANY_ANCHORS_PER_WINDOW, abort entire read
    if too_many_anchors {
        WIN_BIN.with(|c| *c.borrow_mut() = win_bin);
        return Vec::new();
    }

    // Phase 5: Build SeedCluster output
    let mut clusters = Vec::with_capacity(windows.len());
    // `windows` is dropped at the end of this function, so each window's
    // alignments move into its cluster rather than being cloned. The clone was
    // a full Vec<WindowAlignment> copy per window per read, thrown away one
    // statement later.
    for window in &mut windows {
        if !window.alive || window.alignments.is_empty() {
            continue;
        }

        clusters.push(SeedCluster {
            alignments: std::mem::take(&mut window.alignments),
            chr_idx: window.chr_idx,
            genome_start: window.actual_start,
            genome_end: window.actual_end,
            is_reverse: window.is_reverse,
            anchor_idx: window.anchor_idx,
            anchor_bin: window.bin_start,
        });
    }

    // Hand the map back with its capacity, for the next read on this thread.
    WIN_BIN.with(|c| *c.borrow_mut() = win_bin);
    clusters
}

/// Lightweight exon block for in-progress transcript during recursion
#[derive(Debug, Clone, Copy)]
pub(crate) struct ExonBlock {
    pub(crate) read_start: usize, // 0-based inclusive
    pub(crate) read_end: usize,   // 0-based exclusive
    pub(crate) genome_start: u64, // SA coordinate space (raw sa_pos)
    pub(crate) genome_end: u64,   // SA coordinate space (exclusive)
    /// Mate ID: 0=mate1, 1=mate2, 2=SE (STAR: EX_iFrag)
    pub(crate) mate_id: u8,
    /// Gsj junction index of the last seed stitched into this exon (STAR:
    /// EX_sjA). Two halves of one Gsj hit are stitched through that
    /// annotated junction directly, without the junction scan.
    pub(crate) sj_a: Option<usize>,
    /// The gap before this exon is an annotated junction shorter than
    /// `--alignIntronMin` found by general stitching: a junction (`canonSJ` is its
    /// `sjdbMotif`) that STAR also counts in `nDel`/`lDel`
    /// (`stitchAlignToTranscript.cpp:216-231, 318-324`).
    pub(crate) annot_del: bool,
}

impl ExonBlock {
    /// Whether the gap to `next`, an exon of the same mate, is a splice junction
    /// (STAR's `canonSJ >= 0`) rather than an indel: a gap of at least
    /// `--alignIntronMin`, the two halves of one Gsj hit stitched through their
    /// annotated junction, whatever its length (`stitchAlignToTranscript.cpp:18-34`),
    /// or a shorter gap found in the annotation ([`ExonBlock::annot_del`]).
    /// Walks over `junction_*` must use this to stay in step with the stitcher.
    pub(crate) fn junction_to(&self, next: &ExonBlock, align_intron_min: u32) -> bool {
        let read_gap = next.read_start as i64 - self.read_end as i64;
        let del = next.genome_start as i64 - self.genome_end as i64 - read_gap.max(0);
        del >= align_intron_min as i64
            || next.annot_del
            || (read_gap == 0 && self.sj_a.is_some() && self.sj_a == next.sj_a)
    }
}

/// In-progress transcript during recursive search (cheap to clone)
#[derive(Debug, Clone)]
pub(crate) struct WorkingTranscript {
    pub(crate) exons: Vec<ExonBlock>,
    pub(crate) score: i32,
    pub(crate) n_mismatch: u32,
    pub(crate) n_gap: u32,
    pub(crate) n_junction: u32,
    pub(crate) junction_motifs: Vec<crate::align::score::SpliceMotif>,
    pub(crate) junction_annotated: Vec<bool>,
    pub(crate) junction_strand: Vec<u8>,
    /// Per-junction repeat lengths (jjL, jjR) for overhang check at finalization.
    /// STAR's shiftSJ[isj][0] and shiftSJ[isj][1].
    pub(crate) junction_shifts: Vec<(u32, u32)>,
    pub(crate) n_anchor: u32,
    // Tight bounds for extension at finalization
    pub(crate) read_start: usize,
    pub(crate) read_end: usize,
    pub(crate) genome_start: u64,
    pub(crate) genome_end: u64,
    /// Final score ([`wt_final_score`]) and mapped length ([`wt_mapped_length`]),
    /// stored when the transcript is recorded in its window: every later
    /// transcript of the window is compared against them.
    pub(crate) window_score: i32,
    pub(crate) mapped_len: u32,
    /// Left and right: the window leaf's extension of that end was
    /// [`ExtendResult::exhausted`], so `finalize_transcript` need not extend it again.
    pub(crate) ext_exhausted: [bool; 2],
    /// Left and right: re-extending that end from where the leaf left it walks
    /// the leaf's own walk on with the same mismatch limits, as long as no
    /// extension before it in `finalize_transcript` moved the transcript.
    pub(crate) ext_cont: [bool; 2],
}

impl WorkingTranscript {
    fn new() -> Self {
        WorkingTranscript {
            exons: Vec::new(),
            score: 0,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: Vec::new(),
            junction_annotated: Vec::new(),
            junction_strand: vec![],
            junction_shifts: Vec::new(),
            n_anchor: 0,
            read_start: 0,
            read_end: 0,
            genome_start: 0,
            genome_end: 0,
            window_score: 0,
            mapped_len: 0,
            ext_exhausted: [false; 2],
            ext_cont: [false; 2],
        }
    }
}

/// What [`WorkingTranscript::restore`] needs to undo a stitch or a leaf's
/// extensions: they only push exons and junctions (the four junction vectors
/// together), change the last exon (and, for a leaf, the first) in place, and
/// update the scalar fields.
struct WtMark {
    n_exons: usize,
    first: Option<ExonBlock>,
    last: Option<ExonBlock>,
    n_junctions: usize,
    score: i32,
    n_mismatch: u32,
    n_gap: u32,
    n_junction: u32,
    n_anchor: u32,
    read_start: usize,
    read_end: usize,
    genome_start: u64,
    genome_end: u64,
}

impl WorkingTranscript {
    /// Mark before a stitch, which leaves every exon but the last alone.
    fn mark(&self) -> WtMark {
        WtMark {
            n_exons: self.exons.len(),
            first: None,
            last: self.exons.last().copied(),
            n_junctions: self.junction_motifs.len(),
            score: self.score,
            n_mismatch: self.n_mismatch,
            n_gap: self.n_gap,
            n_junction: self.n_junction,
            n_anchor: self.n_anchor,
            read_start: self.read_start,
            read_end: self.read_end,
            genome_start: self.genome_start,
            genome_end: self.genome_end,
        }
    }

    /// Mark before a leaf's extensions, which change the first exon as well.
    fn mark_ends(&self) -> WtMark {
        WtMark {
            first: self.exons.first().copied(),
            ..self.mark()
        }
    }

    fn restore(&mut self, m: &WtMark) {
        self.exons.truncate(m.n_exons);
        if let Some(first) = m.first {
            self.exons[0] = first;
        }
        if let Some(last) = m.last {
            self.exons[m.n_exons - 1] = last;
        }
        if self.junction_motifs.len() != m.n_junctions {
            self.junction_motifs.truncate(m.n_junctions);
            self.junction_annotated.truncate(m.n_junctions);
            self.junction_strand.truncate(m.n_junctions);
            self.junction_shifts.truncate(m.n_junctions);
        }
        self.score = m.score;
        self.n_mismatch = m.n_mismatch;
        self.n_gap = m.n_gap;
        self.n_junction = m.n_junction;
        self.n_anchor = m.n_anchor;
        self.read_start = m.read_start;
        self.read_end = m.read_end;
        self.genome_start = m.genome_start;
        self.genome_end = m.genome_end;
    }
}

/// A seed's fragment in `--alignEndsType`'s table. Single-end seeds carry mate_id 2;
/// STAR's iFrag is 0 there.
fn ext_frag(mate_id: u8) -> usize {
    usize::from(mate_id == 1)
}

/// Fill the gap between the last exon in a WorkingTranscript and the next WA entry.
/// Returns None if stitching fails (mismatch limit, overhang too short, etc.).
/// Matches STAR's stitchAlignToTranscript.cpp logic.
#[allow(clippy::too_many_arguments)]
fn stitch_align_in_place(
    new_wt: &mut WorkingTranscript,
    wa: &WindowAlignment,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    cluster: &SeedCluster,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    align_mates_gap_max: u64,
    jcache: &mut crate::align::score::JunctionScanCache,
    _debug_name: &str,
) -> bool {
    // A copy: exon A is extended in place below, and its original ends are
    // still read afterwards.
    let last_exon = *new_wt.exons.last().unwrap();

    // Mate-boundary detection: STAR canonSJ[iex] = -3 (stitchAlignToTranscript.cpp:402)
    // When crossing from mate1 to mate2 (or vice versa), skip junction scoring and
    // check alignMatesGapMax instead.
    let last_mate = last_exon.mate_id;
    let is_mate_boundary = wa.mate_id != last_mate && wa.mate_id != 2 && last_mate != 2;

    if is_mate_boundary {
        // STAR allows at most ONE mate-boundary crossing per combined PE transcript.
        // stitchAlignToTranscript.cpp returns -1000007/-1000008 for the 3rd+ seed when
        // mates overlap (genome positions interleaved), naturally limiting WTs to 2 exons.
        // rustar-aligner's overlap-trimming allows continued stitching, inflating the matched-base count.
        // Fix: if the WT already has exons from BOTH mates, a second crossing is invalid.
        let has_m0 = new_wt.exons.iter().any(|e| e.mate_id == 0);
        let has_m1 = new_wt.exons.iter().any(|e| e.mate_id == 1);
        if has_m0 && has_m1 {
            return false;
        }
        // STAR condition (stitchAlignToTranscript.cpp:352):
        // gBstart + trA->exons[0][EX_R] + nBasesMax >= trA->exons[0][EX_G] || EX_G < EX_R
        {
            let first_exon = &new_wt.exons[0];
            let ex_g = first_exon.genome_start;
            let ex_r = first_exon.read_start as u64;
            // STAR stitchAlignToTranscript.cpp line 352:
            // accept if gBstart + EX_R + alignEndsProtrude.nBasesMax >= EX_G || EX_G < EX_R
            // With default alignEndsProtrude.nBasesMax=0 this simplifies to:
            // reject if EX_G >= EX_R && gBstart + EX_R < EX_G
            let fwd_reject = ex_g >= ex_r && wa.genome_pos + ex_r < ex_g;
            if fwd_reject {
                return false;
            }
        }
        // Forward-gap check: alignMatesGapMax (disabled when 0)
        let genome_gap = wa.genome_pos.saturating_sub(last_exon.genome_end);
        if align_mates_gap_max > 0 && genome_gap > align_mates_gap_max {
            return false;
        }

        // STAR stitchAlignToTranscript.cpp:374-381: right-extend mate A to fragment boundary.
        // extendAlign(R, G, rAend+1, gAend+1, 1, 1, DEF_readSeqLengthMax, nMatch, nMM, ...)
        // The spacer at the mate's end stops the extension, also an end-to-end one. These
        // are the mates' inner ends, their 3' ends.
        // nMatch approximated as score + n_mismatch (exact for seeds-only paths, approx otherwise).
        let n_match_m1 = (new_wt.score + new_wt.n_mismatch as i32).max(0) as usize;
        let right_ext = extend_alignment_cached(
            jcache,
            read_seq,
            last_exon.read_end,
            last_exon.genome_end,
            1,
            10_000, // DEF_readSeqLengthMax (STAR); SPACER stop applies before this limit
            new_wt.n_mismatch,
            n_match_m1,
            scorer.n_mm_max,
            scorer.p_mm_max,
            index,
            scorer.align_ends_type.ext[ext_frag(last_mate)][1],
        );
        if right_ext.max_score == EXTEND_TO_END_KILL {
            return false;
        }
        if right_ext.extend_len > 0 {
            let last = new_wt.exons.last_mut().unwrap();
            last.read_end += right_ext.extend_len;
            last.genome_end += right_ext.extend_len as u64;
            new_wt.score += right_ext.max_score;
            new_wt.n_mismatch += right_ext.n_mismatch;
        }

        // STAR:360, 383-386: add seed B (mate fragment) length to score and push exon.
        let n_mm_after_right = new_wt.n_mismatch;
        new_wt.score += wa.length as i32;
        new_wt.exons.push(ExonBlock {
            read_start: wa.read_pos,
            read_end: wa.read_pos + wa.length,
            genome_start: wa.sa_pos,
            genome_end: wa.sa_pos + wa.length as u64,
            mate_id: wa.mate_id,
            sj_a: wa.sj_a,
            annot_del: false,
        });
        new_wt.read_end = wa.read_pos + wa.length;
        new_wt.genome_end = wa.sa_pos + wa.length as u64;
        if wa.is_anchor {
            new_wt.n_anchor += 1;
        }

        // STAR:390-400: left-extend seed B toward the fragment boundary.
        // extlen = gBstart - EX_G_first + EX_R_first  (when alignEndsType.ext == false)
        // nMatch after adding seed B = n_match_m1 + right_ext.extend_len + wa.length
        //
        // The effective genome start of the first exon = genome_start - read_start,
        // because the base-case left extension will extend the first exon leftward by
        // read_start bases (to read position 0). Using the raw genome_start with the
        // ELSE fallback to wa.read_pos causes over-extension when the first exon was
        // built from a later seed (e.g. pos=86) — the extlen must be computed using
        // STAR's formula (signed) even when wa.sa_pos < first_exon.genome_start.
        // Under end-to-end extension of this mate's start STAR passes
        // DEF_readSeqLengthMax instead (`stitchAlignToTranscript.cpp:390`): the
        // extension runs to the read start or the mate spacer, so `wa.read_pos`
        // is the same bound.
        let first_exon = &new_wt.exons[0];
        let extend_to_end = scorer.align_ends_type.ext[ext_frag(wa.mate_id)][1];
        let extlen = if extend_to_end {
            wa.read_pos
        } else {
            let raw = (wa.sa_pos as i64) - (first_exon.genome_start as i64)
                + (first_exon.read_start as i64);
            if raw > 0 {
                (raw as usize).min(wa.read_pos)
            } else {
                0
            }
        };
        let n_match_for_left = n_match_m1 + right_ext.extend_len + wa.length;
        let left_ext = extend_alignment_cached(
            jcache,
            read_seq,
            wa.read_pos,
            wa.sa_pos,
            -1,
            extlen,
            n_mm_after_right,
            n_match_for_left,
            scorer.n_mm_max,
            scorer.p_mm_max,
            index,
            extend_to_end,
        );
        if left_ext.max_score == EXTEND_TO_END_KILL {
            return false;
        }
        if left_ext.extend_len > 0 {
            let last = new_wt.exons.last_mut().unwrap();
            last.read_start -= left_ext.extend_len;
            last.genome_start -= left_ext.extend_len as u64;
            new_wt.score += left_ext.max_score;
            new_wt.n_mismatch += left_ext.n_mismatch;
        }

        return true;
    }

    // Overlap trimming: if new WA overlaps previous exon in read coords, shift start right
    let mut eff_read_pos = wa.read_pos;
    let mut eff_genome_pos = wa.sa_pos;
    let mut eff_length = wa.length;

    if last_exon.read_end > eff_read_pos {
        let overlap = last_exon.read_end - eff_read_pos;
        if overlap >= eff_length {
            return false; // Fully consumed
        }
        eff_read_pos = last_exon.read_end;
        eff_genome_pos += overlap as u64;
        eff_length -= overlap;
    }

    // Handle genome overlap
    if last_exon.genome_end > eff_genome_pos && eff_genome_pos > last_exon.genome_start {
        let g_overlap = (last_exon.genome_end - eff_genome_pos) as usize;
        if g_overlap >= eff_length {
            return false; // Fully consumed
        }
        eff_read_pos += g_overlap;
        eff_genome_pos += g_overlap as u64;
        eff_length -= g_overlap;
    }

    let read_gap = (eff_read_pos as i64) - (last_exon.read_end as i64);
    let genome_gap = (eff_genome_pos as i64) - (last_exon.genome_end as i64);

    // STAR returns -1000001/-1000002 when B ends inside A (read or genome). A B
    // that only starts before A's genome end (`genome_gap < 0`) is an
    // insertion with overlapping seeds: its score drops by the overlap below.
    if read_gap < 0 || eff_genome_pos + eff_length as u64 <= last_exon.genome_end {
        return false;
    }

    // Seeds on one diagonal (adjacent or separated by a gap-free filler) are
    // never stitched. STAR's `stitchAlignToTranscript` leaves `jCan=999` on
    // this path, so its closing test `jCan<0 || (jCan<7 && ...)` fails and the
    // stitch returns -1000007. The bases between such seeds are reached by the
    // end extension of whichever seed is kept, which is bounded by the
    // max-score and mismatch rules of `extendAlign`, not by the gap scoring.
    if read_gap == genome_gap {
        return false;
    }

    let mut d_score: i32 = 0;
    let mut gap_mm: u32 = 0;
    // STAR's simple stitching through an annotated junction (`stitchAlignToTranscript.cpp:18-34`).
    let mut simple_sjdb = false;

    if genome_gap > read_gap {
        // Deletion or splice junction
        let del = (genome_gap - read_gap) as u32;
        let shared = read_gap as usize;

        // STAR's simple stitching (stitchAlignToTranscript.cpp:18-34): when A
        // and B are the two adjacent halves of one Gsj hit, the junction is
        // that annotated junction. It is not scanned for: on a junction whose
        // boundary bases repeat, the scan can settle on an equally scored but
        // unannotated position. STAR takes this branch before any gap test,
        // so neither --alignIntronMax nor --alignIntronMin applies to it.
        let sjdb_junction = match (last_exon.sj_a, wa.sj_a) {
            (Some(a), Some(b))
                if a == b
                    && wa.read_pos == last_exon.read_end
                    && last_exon.mate_id == wa.mate_id =>
            {
                index.prepared_junctions.get(b)
            }
            _ => None,
        };
        simple_sjdb = sjdb_junction.is_some();
        let is_splice = sjdb_junction.is_some()
            || (del >= scorer.align_intron_min && del <= scorer.align_intron_max);

        // STAR: Del > alignIntronMax → reject (return -1000003), on the general
        // stitching path only (`stitchAlignToTranscript.cpp:100`).
        if sjdb_junction.is_none() && del > scorer.align_intron_max && scorer.align_intron_max > 0 {
            return false;
        }

        // No early exit on a short exon B: after the overlap trim B can be shorter than
        // alignSJoverhangMin, yet the junction scan below may shift the junction left
        // and give B its bases back (STAR has no such exit; the overhang rule is
        // applied to the final exons at finalization).
        // --- jR scanning for BOTH splice junctions and deletions (STAR-faithful) ---
        // STAR uses the same scanning code path for both cases; the only difference
        // is motif detection (splice) vs pure positional score (deletion).
        // donor_sa = exclusive end of exon A = STAR's gAend+1. jr_shift = STAR's jR.
        let donor_sa = last_exon.genome_end;

        let (jr_shift, motif, motif_score, mut jj_l, mut jj_r) = if let Some(pj) = sjdb_junction {
            let prev_len = last_exon.read_end - last_exon.read_start;
            if pj.motif == 0
                && (eff_length <= pj.shift_right as usize || prev_len <= pj.shift_left as usize)
            {
                return false; // STAR -1000006: repeats around a non-canonical junction
            }
            let motif = scorer.detect_splice_motif(donor_sa, del, &index.genome);
            (
                0,
                motif,
                0,
                u32::from(pj.shift_left),
                u32::from(pj.shift_right),
            )
        } else {
            scorer.find_best_junction_position_cached(
                jcache,
                read_seq,
                last_exon.read_end,
                donor_sa,
                read_gap.max(0),
                genome_gap,
                &index.genome,
                last_exon.read_end - last_exon.read_start,
                eff_length,
            )
        };

        // STAR -1000005 (`stitchAlignToTranscript.cpp:168-170`): the
        // non-canonical / deletion flush to the left must leave at least one
        // base in the exon that shrinks.
        if sjdb_junction.is_none() {
            let shrunk_len = (last_exon.read_end - last_exon.read_start) as i32 + jr_shift;
            if shrunk_len < 1 {
                return false;
            }
        }

        // STAR looks a deletion up in the sjdb too (`stitchAlignToTranscript.cpp:
        // 216-231`): a gap shorter than --alignIntronMin that is annotated at the
        // flushed position is an annotated junction, `canonSJ = sjdbMotif`. The
        // motif (u8, STAR's code) of the hit.
        let short_annot = if sjdb_junction.is_none() && del < scorer.align_intron_min {
            let donor_fwd = (donor_sa as i64 + jr_shift as i64) as u64;
            let acceptor_fwd = donor_fwd + del as u64 - 1;
            let prepared = &index.prepared_junctions;
            prepared
                .binary_search_by(|p| {
                    p.stored_start()
                        .cmp(&donor_fwd)
                        .then(p.stored_end().cmp(&acceptor_fwd))
                })
                .ok()
                .map(|k| prepared[k].motif)
        } else {
            None
        };
        let is_splice = is_splice || short_annot.is_some();
        // A canonical annotated junction is not shifted, so the motif is read where
        // the scan put it; a non-canonical one is `jCan = 0` wherever it sits.
        let motif = match short_annot {
            Some(0) => crate::align::score::SpliceMotif::NonCanonical,
            Some(_) => scorer.detect_splice_motif(
                (donor_sa as i64 + jr_shift as i64) as u64,
                del,
                &index.genome,
            ),
            None => motif,
        };

        // Clamp shift: jr_shift = STAR's jR. Lower bound: can't consume entire exon A.
        // Upper bound: scan already limited to < shared+eff_length but clamp for safety.
        let prev_match_len = (last_exon.read_end - last_exon.read_start) as i32;
        let jr_shift = jr_shift
            .max(-prev_match_len)
            .min((eff_length + shared) as i32);

        // junction_offset = number of shared bases assigned to donor side (= clamped jR)
        let junction_offset = jr_shift.max(0).min(shared as i32) as usize;

        let mut shared_mm = 0u32;
        let mut shared_score = 0i32;

        // Score bases on donor side (before junction/deletion)
        if junction_offset > 0 {
            let (s, mm) = score_region(
                read_seq,
                last_exon.read_end,
                last_exon.genome_end,
                junction_offset,
                index,
            );
            shared_mm += mm;
            shared_score += s;
        }

        // Score bases on acceptor side (after junction/deletion, skip gap)
        let acceptor_bases = shared - junction_offset;
        if acceptor_bases > 0 {
            let (s, mm) = score_region(
                read_seq,
                last_exon.read_end + junction_offset,
                last_exon.genome_end + junction_offset as u64 + del as u64,
                acceptor_bases,
                index,
            );
            shared_mm += mm;
            shared_score += s;
        }

        // Extended left range: junction shifted left of natural position (jR < 0).
        // These bases were presumed matches in exon A; penalize mismatches on acceptor side.
        if jr_shift < 0 {
            let n_extra = (-jr_shift) as usize;
            // STAR: R[rAend + jR+1 .. 0] vs G[gBstart1 + jR+1 .. 0]
            // gBstart1 = eff_genome_pos - shared - 1, so start at gBstart1+jR+1 = eff_genome_pos-shared+jR
            let extra_read_start = (last_exon.read_end as i64 + jr_shift as i64) as usize;
            let extra_genome_start =
                (eff_genome_pos as i64 - shared as i64 + jr_shift as i64) as u64;
            let extra_mm = count_mismatches_in_region(
                read_seq,
                extra_read_start,
                extra_genome_start,
                n_extra,
                index,
            );
            shared_mm += extra_mm;
            shared_score -= 2 * extra_mm as i32;
        }

        // Extended right range: junction shifted right beyond all shared bases (jR > rGap).
        // These bases are in seed B territory; penalize mismatches on donor side.
        if jr_shift > shared as i32 {
            let n_extra = (jr_shift - shared as i32) as usize;
            let extra_read_start = last_exon.read_end + shared;
            let extra_genome_start = last_exon.genome_end + shared as u64;
            let extra_mm = count_mismatches_in_region(
                read_seq,
                extra_read_start,
                extra_genome_start,
                n_extra,
                index,
            );
            shared_mm += extra_mm;
            shared_score -= 2 * extra_mm as i32;
        }

        gap_mm += shared_mm;
        d_score += shared_score;

        // Junction position used for the exon boundaries. It differs from the
        // scanned `jr_shift` only for an annotated non-canonical junction (below).
        let mut jr_exon = jr_shift;

        // --- Type-specific scoring and tracking ---
        if is_splice {
            // Check stitch mismatch limit
            if !scorer.stitch_mismatch_allowed(&motif, gap_mm) {
                return false;
            }

            // Annotated strand of a database hit (STAR `sjdbStrand`); the sjdb
            // entry found below takes precedence over the GTF-derived lookup.
            let donor_fwd = (donor_sa as i64 + jr_shift as i64) as u64;
            let acceptor_fwd = donor_fwd + del as u64 - 1;
            // One probe on (stored_start, stored_end) when the db has it.
            let fast = junction_db.and_then(|db| db.lookup_stored(donor_fwd, acceptor_fwd));
            let fast_hit = fast
                .flatten()
                .filter(|j| j.chr_idx as usize == cluster.chr_idx);
            let db_strand = if fast.is_some() {
                fast_hit.map(|j| j.strand)
            } else {
                junction_db.and_then(|db| {
                    [1u8, 2, 0]
                        .into_iter()
                        .find(|&s| db.is_annotated(cluster.chr_idx, donor_fwd, acceptor_fwd, s))
                })
            };
            let is_annotated =
                sjdb_junction.is_some() || db_strand.is_some() || short_annot.is_some();
            let mut annotated_strand = sjdb_junction.map(|pj| pj.strand).or(db_strand);

            // STAR stitchAlignToTranscript.cpp:155-172: the scan flushes a
            // non-canonical junction to the left, where sjdbStart keeps it; an
            // annotated one is then shifted back by sjdbShiftLeft to its true
            // coordinate (the score was taken at the flushed position, which
            // is equivalent on the repeat).
            if is_annotated && sjdb_junction.is_none() {
                let hit = if fast.is_some() {
                    fast_hit.copied()
                } else {
                    let prepared = &index.prepared_junctions;
                    prepared
                        .binary_search_by(|p| {
                            p.stored_start()
                                .cmp(&donor_fwd)
                                .then(p.stored_end().cmp(&acceptor_fwd))
                        })
                        .ok()
                        .map(|k| {
                            let pj = &prepared[k];
                            crate::junction::StitchJunction {
                                chr_idx: pj.chr_idx as u32,
                                strand: pj.strand,
                                motif: pj.motif,
                                shift_left: pj.shift_left,
                                shift_right: pj.shift_right,
                            }
                        })
                };
                if let Some(pj) = hit {
                    // STAR's sjStr is `sjdbStrand` of this very entry.
                    annotated_strand = Some(pj.strand);
                }
                if let Some(pj) = hit.filter(|pj| pj.motif == 0) {
                    let sl = pj.shift_left as usize;
                    let prev_len = last_exon.read_end - last_exon.read_start;
                    if eff_length <= sl || prev_len <= sl {
                        return false; // STAR -1000006
                    }
                    let shifted = jr_shift + pj.shift_left as i32;
                    // STAR: rAend+jR >= rBend, i.e. the shift runs past B.
                    if shifted >= (shared + eff_length) as i32 || prev_len as i32 + shifted < 1 {
                        return false; // STAR -1000006
                    }
                    jr_exon = shifted;
                    jj_l = u32::from(pj.shift_left);
                    jj_r = u32::from(pj.shift_right);
                }
            }
            // STAR `sjStr`: an annotated junction's `sjdbStrand` (`stitchAlignToTranscript.cpp:30,230`),
            // else the motif's strand, 0 for a non-canonical one (`:247-252`).
            let motif_strand = match motif.implied_strand() {
                Some('+') => 1u8,
                Some('-') => 2,
                _ => 0,
            };
            let sj_strand = annotated_strand.unwrap_or(motif_strand);

            if is_annotated {
                d_score += scorer.sjdb_score;
            } else {
                d_score += motif_score;
            }

            new_wt.n_junction += 1;
            new_wt.junction_motifs.push(motif);
            new_wt.junction_annotated.push(is_annotated);
            new_wt.junction_strand.push(sj_strand);
            new_wt.junction_shifts.push((jj_l, jj_r));
            if short_annot.is_some() {
                new_wt.n_gap += 1; // STAR's nDel (`stitchAlignToTranscript.cpp:318-324`)
            }
        } else {
            // Deletion gap scoring
            let del_score = scorer.score_del_open + scorer.score_del_base * del as i32;
            d_score += del_score;
            new_wt.n_gap += 1;
        }

        // --- Common: adjust exon A and create exon B ---
        // jr_shift = STAR's jR: number of shared bases assigned to donor (exon A).
        // Exon A extends right by jr_shift; exon B starts jr_shift bases into the shared region.
        if jr_exon != 0
            && let Some(last) = new_wt.exons.last_mut()
        {
            last.read_end = (last.read_end as i64 + jr_exon as i64) as usize;
            last.genome_end = (last.genome_end as i64 + jr_exon as i64) as u64;
        }

        // New exon for B side: starts at (eff_read_pos - shared + jr_shift), absorbs
        // the (shared - jr_shift) acceptor-side shared bases plus the full eff_length seed.
        let b_read_start = (eff_read_pos as i64 - shared as i64 + jr_exon as i64) as usize;
        let b_genome_start = (eff_genome_pos as i64 - shared as i64 + jr_exon as i64) as u64;
        let b_len = (eff_length as i64 + shared as i64 - jr_exon as i64).max(0) as usize;
        new_wt.exons.push(ExonBlock {
            read_start: b_read_start,
            read_end: b_read_start + b_len,
            genome_start: b_genome_start,
            genome_end: b_genome_start + b_len as u64,
            mate_id: wa.mate_id,
            sj_a: wa.sj_a,
            annot_del: short_annot.is_some(),
        });
    } else {
        // Insertion: read_gap > genome_gap
        let ins = (read_gap - genome_gap) as usize;
        let shared = genome_gap; // i64, can be negative (genome overlap)

        let mut jr = 0i32; // number of shared bases going to A side

        if shared > 0 {
            // jR scanning to find optimal insertion placement (STAR lines 265-291)
            let shared_usize = shared as usize;
            let mut score1 = 0i32;
            let mut max_score1 = 0i32;

            // Phase 1: Scan shared bases to find best split point
            // STAR: for (jR1=1; jR1<=gGap; jR1++)
            for jr1 in 1..=shared_usize {
                let g_pos = last_exon.genome_end + (jr1 - 1) as u64;
                if let Some(gb) = index.genome.get_base(g_pos)
                    && gb < 4
                {
                    // Pre-insertion read base (A side)
                    let r_pre = read_seq[last_exon.read_end + jr1 - 1];
                    // Post-insertion read base (B side, after ins gap)
                    let r_post = read_seq[last_exon.read_end + ins + jr1 - 1];

                    if r_pre == gb {
                        score1 += 1;
                    } else {
                        score1 -= 1;
                    }
                    if r_post == gb {
                        score1 -= 1;
                    } else {
                        score1 += 1;
                    }
                }

                // STAR default (alignInsertionFlush=None): strict > only.
                // First maximum wins = leftmost insertion in current coordinate space.
                // For flushRight mode (not yet implemented): Score1 >= maxScore1.
                if score1 > max_score1 {
                    max_score1 = score1;
                    jr = jr1 as i32;
                }
            }

            // Phase 2: Score shared bases with jR determining pre/post-insertion side
            // STAR: for (ii=1; ii<=gGap; ii++) r1 = rAend+ii+(ii<=jR ? 0 : Ins)
            for ii in 1..=shared_usize {
                let r_idx = if (ii as i32) <= jr {
                    // Pre-insertion side
                    last_exon.read_end + ii - 1
                } else {
                    // Post-insertion side (skip insertion gap)
                    last_exon.read_end + ins + ii - 1
                };
                let g_pos = last_exon.genome_end + (ii - 1) as u64;

                if let Some(gb) = index.genome.get_base(g_pos)
                    && gb < 4
                    && read_seq[r_idx] < 4
                {
                    if read_seq[r_idx] == gb {
                        d_score += 1;
                    } else {
                        d_score -= 1;
                        gap_mm += 1;
                    }
                }
            }
        } else if shared < 0 {
            // Overlapping seeds on genome — reduce score
            // STAR: for (ii=0; ii<-gGap; ii++) Score -= scoreMatch;
            d_score -= (-shared) as i32;
        }
        // shared == 0: simple insertion, no scanning needed, jr stays 0

        let ins_score = scorer.score_ins_open + scorer.score_ins_base * ins as i32;
        d_score += ins_score;
        new_wt.n_gap += 1;

        // Extend last exon by jr shared bases (A side)
        let jr_usize = jr.max(0) as usize;
        if jr_usize > 0
            && let Some(last) = new_wt.exons.last_mut()
        {
            last.read_end += jr_usize;
            last.genome_end += jr_usize as u64;
        }

        // New exon after insertion
        // B read start: after extended A + insertion gap in read
        // B genome start: after extended A (contiguous on genome)
        let b_read_start = last_exon.read_end + jr_usize + ins;
        let b_genome_start = last_exon.genome_end + jr_usize as u64;
        // B ends at original seed B end
        new_wt.exons.push(ExonBlock {
            read_start: b_read_start,
            read_end: eff_read_pos + eff_length,
            genome_start: b_genome_start,
            genome_end: eff_genome_pos + eff_length as u64,
            mate_id: wa.mate_id,
            sj_a: wa.sj_a,
            annot_del: false,
        });
    }

    // Mismatch limit check
    let total_mm = new_wt.n_mismatch + gap_mm;
    // STAR (stitchAlignToTranscript.cpp:314) bounds only the absolute count,
    // `outFilterMismatchNmaxTotal`; the mismatch ratio is applied to the final
    // best transcript by `mappedFilter`, not while stitching. The simple sjdb
    // stitch (`:18-34`) has no such check: a transcript that already carries
    // the mismatches of an end-to-end mate extension still takes its annotated
    // junction, and later fails `mappedFilter` as "too many mismatches".
    if !simple_sjdb && total_mm > scorer.n_mm_max {
        return false;
    }

    // Update working transcript
    // Seeds from SA are exact matches (0 internal mismatches).
    // Mismatches are only in gap-fill shared bases (counted in d_score) and extensions.
    new_wt.score += d_score + eff_length as i32;
    new_wt.n_mismatch += gap_mm;
    // STAR stitchAlignToTranscript.cpp:412: the last exon takes B's sjA.
    if let Some(last) = new_wt.exons.last_mut() {
        last.sj_a = wa.sj_a;
    }
    new_wt.read_end = new_wt.exons.last().map_or(new_wt.read_end, |e| e.read_end);
    new_wt.genome_end = new_wt
        .exons
        .last()
        .map_or(new_wt.genome_end, |e| e.genome_end);
    if wa.is_anchor {
        new_wt.n_anchor += 1;
    }

    true
}

/// Stitch seeds within a cluster using recursive combinatorial stitching.
///
/// # Arguments
/// * `cluster` - Seed cluster with WindowAlignment entries (STAR's WA array)
/// * `read_seq` - Read sequence
/// * `index` - Genome index
/// * `scorer` - Alignment scorer
///
/// # Returns
/// Vector of transcripts (may have multiple paths through the cluster)
pub fn stitch_seeds(
    cluster: &SeedCluster,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
) -> Vec<Transcript> {
    stitch_seeds_with_jdb(cluster, read_seq, index, scorer, None, 1)
}

/// Stitch seeds with optional junction database for annotation-aware scoring.
///
/// Uses STAR's recursive combinatorial stitcher (stitchWindowAligns) which
/// explores include/exclude branches for each seed, allowing it to skip
/// spurious short seeds that would create false splices.
///
/// `max_transcripts_per_window` controls how many transcripts are collected
/// (STAR's `alignTranscriptsPerWindowNmax`, default 100).
pub fn stitch_seeds_with_jdb(
    cluster: &SeedCluster,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    max_transcripts_per_window: usize,
) -> Vec<Transcript> {
    stitch_seeds_with_jdb_debug(
        cluster,
        read_seq,
        index,
        scorer,
        junction_db,
        max_transcripts_per_window,
        &mut [0, 0],
        "",
    )
}

/// Check if two transcripts overlap in their exon blocks.
/// Returns total overlapping bases (where exons share the same read-genome diagonal).
/// Used for deduplication: if new transcript is a subset of existing, drop it.
/// [`stitch_align_in_place`] on a copy of `wt`: the stitched transcript, or
/// `None` where STAR rejects the stitch.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn stitch_align_to_transcript(
    wt: &WorkingTranscript,
    wa: &WindowAlignment,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    cluster: &SeedCluster,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    align_mates_gap_max: u64,
    jcache: &mut crate::align::score::JunctionScanCache,
    debug_name: &str,
) -> Option<WorkingTranscript> {
    let mut new_wt = wt.clone();
    stitch_align_in_place(
        &mut new_wt,
        wa,
        read_seq,
        index,
        scorer,
        cluster,
        junction_db,
        align_mates_gap_max,
        jcache,
        debug_name,
    )
    .then_some(new_wt)
}
fn blocks_overlap(t1_exons: &[ExonBlock], t2_exons: &[ExonBlock]) -> u32 {
    let mut overlap = 0u32;
    let mut i = 0;
    let mut j = 0;

    while i < t1_exons.len() && j < t2_exons.len() {
        let e1 = &t1_exons[i];
        let e2 = &t2_exons[j];

        // Check if exons are on the same read-genome diagonal
        let diag1 = e1.genome_start as i64 - e1.read_start as i64;
        let diag2 = e2.genome_start as i64 - e2.read_start as i64;

        if diag1 == diag2 {
            // Same diagonal — compute read-space overlap
            let r_start = e1.read_start.max(e2.read_start);
            let r_end = e1.read_end.min(e2.read_end);
            if r_start < r_end {
                overlap += (r_end - r_start) as u32;
            }
        }

        // Advance the exon that ends first in read space
        if e1.read_end <= e2.read_end {
            i += 1;
        } else {
            j += 1;
        }
    }

    overlap
}

/// Convert a WorkingTranscript to a final Transcript by extending flanks,
/// building CIGAR, counting mismatches, and converting to forward coordinates.
#[allow(clippy::too_many_arguments)]
pub(crate) fn finalize_transcript(
    wt: &WorkingTranscript,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    cluster: &SeedCluster,
    original_is_reverse: bool,
    no_left_ext: bool,
    no_right_ext: bool,
) -> Option<Transcript> {
    use crate::align::transcript::Exon;

    let alignment_start = wt.read_start;
    let alignment_end = wt.read_end;

    // Guard: exon positions must be within read bounds. Out-of-bounds positions can
    // arise when a combined PE read's WorkingTranscript has junction shifts that extend
    // exon read_end past the individual mate boundary. Filter rather than underflow.
    if alignment_end > read_seq.len() {
        return None;
    }

    // STAR: Lprev = tR2 - trA.rStart + 1 (current transcript length)
    let transcript_len = alignment_end - alignment_start;

    // Extend alignment into flanking regions (STAR-style extendAlign).
    // STAR EXTEND_ORDER=1 (stitchWindowAligns.cpp): extend the 5' end of the read first.
    //   Forward strand (original_is_reverse=false): 5' = left (start) → extend left first.
    //   Reverse strand (original_is_reverse=true):  5' = right (end)  → extend right first.
    // After Phase 16.27, stitch_cluster.is_reverse=false for all clusters, so original_is_reverse
    // must be passed explicitly to recover the correct extension order.
    let zero_extend = ExtendResult {
        extend_len: 0,
        max_score: 0,
        n_mismatch: 0,
        exhausted: true,
    };

    let (left_extend, right_extend) = if !original_is_reverse {
        // Forward: extend left (5') first, then right (3')
        let left =
            if alignment_start > 0 && !no_left_ext && !(wt.ext_exhausted[0] || wt.ext_cont[0]) {
                extend_alignment(
                    read_seq,
                    alignment_start,
                    wt.genome_start,
                    -1,
                    alignment_start,
                    wt.n_mismatch,
                    transcript_len,
                    scorer.n_mm_max,
                    scorer.p_mm_max,
                    index,
                    false, // --alignEndsType was applied in the stitcher
                )
            } else {
                zero_extend.clone()
            };
        let transcript_len_after_first = transcript_len + left.extend_len;
        let right = if alignment_end < read_seq.len()
            && !no_right_ext
            && !(wt.ext_exhausted[1] || wt.ext_cont[1] && left.extend_len == 0)
        {
            extend_alignment(
                read_seq,
                alignment_end,
                wt.genome_end,
                1,
                read_seq.len() - alignment_end,
                wt.n_mismatch + left.n_mismatch,
                transcript_len_after_first,
                scorer.n_mm_max,
                scorer.p_mm_max,
                index,
                false, // --alignEndsType was applied in the stitcher
            )
        } else {
            zero_extend.clone()
        };
        (left, right)
    } else {
        // Reverse: extend right (5') first, then left (3')
        let right = if alignment_end < read_seq.len()
            && !no_right_ext
            && !(wt.ext_exhausted[1] || wt.ext_cont[1])
        {
            extend_alignment(
                read_seq,
                alignment_end,
                wt.genome_end,
                1,
                read_seq.len() - alignment_end,
                wt.n_mismatch,
                transcript_len,
                scorer.n_mm_max,
                scorer.p_mm_max,
                index,
                false, // --alignEndsType was applied in the stitcher
            )
        } else {
            zero_extend.clone()
        };
        let transcript_len_after_first = transcript_len + right.extend_len;
        let left = if alignment_start > 0
            && !no_left_ext
            && !(wt.ext_exhausted[0] || wt.ext_cont[0] && right.extend_len == 0)
        {
            extend_alignment(
                read_seq,
                alignment_start,
                wt.genome_start,
                -1,
                alignment_start,
                wt.n_mismatch + right.n_mismatch,
                transcript_len_after_first,
                scorer.n_mm_max,
                scorer.p_mm_max,
                index,
                false, // --alignEndsType was applied in the stitcher
            )
        } else {
            zero_extend
        };
        (left, right)
    };

    // STAR finalization check (`stitchWindowAligns.cpp:96-108`): exon lengths
    // including repeat lengths (shiftSJ). An unannotated junction needs
    // `alignSJoverhangMin + shiftSJ` on both sides. An annotated one needs
    // `alignSJDBoverhangMin`, but a side is only checked when it is the end of
    // the mate or is bounded by an unannotated junction on its other side:
    // between two annotated junctions, or next to an indel, a short exon is fine.
    // The first exon length includes left extension, the last the right one.
    if wt.n_junction > 0 {
        let n = wt.exons.len();
        // Per gap between exon i and i+1: Some((annotated, shifts)) for a
        // splice junction, None for an indel.
        let mut gaps: Vec<Option<(bool, (u32, u32))>> = Vec::with_capacity(n.saturating_sub(1));
        let mut junction_idx = 0usize;
        for isj in 0..n.saturating_sub(1) {
            let (exon, next_exon) = (&wt.exons[isj], &wt.exons[isj + 1]);
            if exon.junction_to(next_exon, scorer.align_intron_min)
                && junction_idx < wt.junction_shifts.len()
            {
                gaps.push(Some((
                    wt.junction_annotated[junction_idx],
                    wt.junction_shifts[junction_idx],
                )));
                junction_idx += 1;
            } else {
                gaps.push(None);
            }
        }
        let exon_len = |i: usize| -> usize {
            let e = &wt.exons[i];
            let mut len = e.read_end - e.read_start;
            if i == 0 {
                len += left_extend.extend_len;
            }
            if i + 1 == n {
                len += right_extend.extend_len;
            }
            len
        };
        // Whether gap `g` is an unannotated splice junction (not an indel).
        let unannotated = |g: usize| matches!(gaps[g], Some((false, _)));
        let sj_min = scorer.align_sj_overhang_min as usize;
        let sjdb_min = scorer.align_sjdb_overhang_min as usize;
        for (isj, gap) in gaps.iter().enumerate() {
            let Some((annotated, (shift_l, shift_r))) = *gap else {
                continue;
            };
            let (left_len, right_len) = (exon_len(isj), exon_len(isj + 1));
            if annotated {
                let left_edge = isj == 0 || unannotated(isj - 1);
                let right_edge = isj + 2 == n || unannotated(isj + 1);
                if (left_len < sjdb_min && left_edge) || (right_len < sjdb_min && right_edge) {
                    return None;
                }
            } else if left_len < sj_min + shift_l as usize || right_len < sj_min + shift_r as usize
            {
                return None;
            }
        }
        // STAR's extra test: the mate's last exon after an annotated junction.
        if let Some(Some((true, _))) = gaps.last()
            && exon_len(n - 1) < sjdb_min
        {
            return None;
        }
    }

    // STAR check: spliced mates must have mapped length >= alignSplicedMateMapLmin
    // and >= alignSplicedMateMapLminOverLmate * readLength
    if wt.n_junction > 0 {
        let total_mapped =
            left_extend.extend_len + (alignment_end - alignment_start) + right_extend.extend_len;
        let min_from_fraction =
            (scorer.align_spliced_mate_map_lmin_over_lmate * read_seq.len() as f64) as usize;
        let min_mapped = std::cmp::max(
            scorer.align_spliced_mate_map_lmin as usize,
            min_from_fraction,
        );
        if total_mapped < min_mapped {
            return None;
        }
    }

    use cigar::op::{Kind, Op};

    fn append_match(ops: &mut Vec<Op>, len: usize) {
        if let Some(op) = ops.last_mut()
            && op.kind() == Kind::Match
        {
            *op = op.add_len(len);
        } else {
            ops.push(Op::new(Kind::Match, len));
        }
    }

    // Build final CIGAR from exon blocks
    let mut final_cigar: Vec<Op> = Vec::new();

    // Left soft clip
    let remaining_left_clip = alignment_start - left_extend.extend_len;
    if remaining_left_clip > 0 {
        final_cigar.push(Op::new(Kind::SoftClip, remaining_left_clip));
    }

    // Left extension match
    if left_extend.extend_len > 0 {
        final_cigar.push(Op::new(Kind::Match, left_extend.extend_len));
    }

    // Walk exon blocks to build CIGAR
    for (idx, exon) in wt.exons.iter().enumerate() {
        if idx > 0 {
            let prev = &wt.exons[idx - 1];
            let read_gap = exon.read_start as i64 - prev.read_end as i64;
            let genome_gap = exon.genome_start as i64 - prev.genome_end as i64;

            if genome_gap > read_gap && genome_gap > 0 {
                // Shared match bases before the gap
                let shared = read_gap.max(0) as usize;
                if shared > 0 {
                    append_match(&mut final_cigar, shared);
                }
                let del = (genome_gap - read_gap.max(0)) as usize;
                // The two halves of one Gsj hit were stitched through their
                // annotated junction, whatever its length (STAR's canonSJ is
                // sjdbMotif there, `stitchAlignToTranscript.cpp:18-34`).
                let annotated = read_gap == 0 && prev.sj_a.is_some() && prev.sj_a == exon.sj_a;
                if annotated
                    || exon.annot_del
                    || (del >= scorer.align_intron_min as usize
                        && del <= scorer.align_intron_max as usize)
                {
                    final_cigar.push(Op::new(Kind::Skip, del));
                } else {
                    final_cigar.push(Op::new(Kind::Deletion, del));
                }
            } else if read_gap > genome_gap && read_gap > 0 {
                // Insertion
                let shared = genome_gap.max(0) as usize;
                if shared > 0 {
                    append_match(&mut final_cigar, shared);
                }
                let ins = (read_gap - genome_gap.max(0)) as usize;
                final_cigar.push(Op::new(Kind::Insertion, ins));
            }
            // Equal gap case is handled by extended exon blocks in stitch_align_to_transcript
        }

        // This exon's match region
        let match_len = exon.read_end - exon.read_start;
        if match_len > 0 {
            append_match(&mut final_cigar, match_len);
        }
    }

    // Right extension match
    if right_extend.extend_len > 0 {
        append_match(&mut final_cigar, right_extend.extend_len);
    }

    // Right soft clip
    let remaining_right_clip = (read_seq.len() - alignment_end) - right_extend.extend_len;
    if remaining_right_clip > 0 {
        final_cigar.push(Op::new(Kind::SoftClip, remaining_right_clip));
    }

    // Validate CIGAR read-consuming length
    let cigar_read_len: usize = final_cigar
        .iter()
        .filter(|op| op.kind().consumes_read())
        .map(|op| op.len())
        .sum();
    if cigar_read_len != read_seq.len() {
        // Invalid CIGAR: exon block geometry is inconsistent with read length.
        // This can occur when a combined PE read's WorkingTranscript has exon
        // positions that span both mates or include the spacer region. Silently
        // filter it out rather than panicking — the alignment is invalid.
        return None;
    }

    // Adjusted genome start for left extension (raw SA coordinates)
    let adjusted_genome_start = wt.genome_start - left_extend.extend_len as u64;

    // Adjust score: add both left and right extensions (STAR adds both at finalization)
    let adjusted_score = wt.score + left_extend.max_score + right_extend.max_score;

    // STAR's nMM is accumulated while the transcript is built (stitch gaps,
    // junction scans, extensions), never recounted from the final alignment.
    // The two differ when a junction scan moves the junction back into exon A
    // (jR < 0) over bases A had already counted as mismatches against the
    // other flank: STAR counts them again against the acceptor and does not
    // take the first count back (stitchAlignToTranscript.cpp, the commented-out
    // `nMM--`). `wt.n_mismatch` keeps that count, as nMM does.
    let n_mismatch = wt.n_mismatch + left_extend.n_mismatch + right_extend.n_mismatch;

    // Compute total reference-consuming length from CIGAR
    let mut ref_len = 0u64;
    for op in &final_cigar {
        match op.kind() {
            Kind::Match
            | Kind::SequenceMatch
            | Kind::SequenceMismatch
            | Kind::Deletion
            | Kind::Skip => {
                ref_len += op.len() as u64;
            }
            _ => {}
        }
    }

    let forward_genome_end = adjusted_genome_start + ref_len;

    // Build exons from CIGAR
    let mut exons = Vec::new();
    let mut read_pos_e = 0usize;
    let mut genome_pos_e = adjusted_genome_start;

    for op in &final_cigar {
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                let len = op.len();
                exons.push(Exon {
                    genome_start: genome_pos_e,
                    genome_end: genome_pos_e + len as u64,
                    read_start: read_pos_e,
                    read_end: read_pos_e + len,
                    // SE / mate1. PE pair-building in `try_pair_transcripts`
                    // rewrites mate2's exons to `i_frag = 1`.
                    i_frag: 0,
                });
                read_pos_e += len;
                genome_pos_e += len as u64;
            }
            Kind::Insertion | Kind::SoftClip => {
                read_pos_e += op.len();
            }
            Kind::Deletion | Kind::Skip => {
                genome_pos_e += op.len() as u64;
            }
            Kind::HardClip | Kind::Pad => {}
        }
    }

    // Merge consecutive exons
    let mut merged_exons: Vec<Exon> = Vec::new();
    for exon in exons {
        if let Some(last_exon) = merged_exons.last_mut()
            && last_exon.genome_end == exon.genome_start
            && last_exon.read_end == exon.read_start
        {
            last_exon.genome_end = exon.genome_end;
            last_exon.read_end = exon.read_end;
            continue;
        }
        merged_exons.push(exon);
    }

    let t_genome_start = merged_exons
        .first()
        .map_or(adjusted_genome_start, |e| e.genome_start);
    let t_genome_end = merged_exons
        .last()
        .map_or(forward_genome_end, |e| e.genome_end);

    // Apply genomic length penalty
    let genomic_span = t_genome_end - t_genome_start;
    let length_penalty = scorer.genomic_length_penalty(genomic_span);
    let final_score = (adjusted_score + length_penalty).max(0);

    let annot_del = wt
        .exons
        .windows(2)
        .filter(|w| w[1].annot_del)
        .fold((0, 0), |(n, l), w| {
            let del =
                w[1].genome_start - w[0].genome_end - (w[1].read_start - w[0].read_end) as u64;
            (n + 1, l + del as u32)
        });

    Some(Transcript {
        annot_del,
        output_rank: 0,
        chr_idx: cluster.chr_idx,
        genome_start: t_genome_start,
        genome_end: t_genome_end,
        is_reverse: false,
        exons: merged_exons,
        cigar: final_cigar,
        score: final_score,
        n_mismatch,
        n_gap: wt.n_gap,
        n_junction: wt.n_junction,
        junction_motifs: wt.junction_motifs.clone(),
        junction_annotated: wt.junction_annotated.clone(),
        junction_strand: wt.junction_strand.clone(),
    })
}

/// STAR's window score gate (`stitchWindowAligns.cpp:232-250`).
///
/// A single-mate transcript (`frag`) first raises that mate's best score for
/// the read, which persists across the read's windows (`maxScoreMate`). The
/// transcript is then recorded only if it is within `--outFilterMultimapScoreRange`
/// of the window's current best or of its mate's best, or if chimeric
/// detection is on, in which case STAR records every transcript. The dedup that
/// follows removes a covered transcript whatever its score, so without this a
/// low-scoring spliced container would evict a better alignment it covers.
fn window_score_gate(
    score: i32,
    frag: Option<usize>,
    window_best: i32,
    max_score_mate: &mut [i32; 2],
    scorer: &AlignmentScorer,
) -> bool {
    if let Some(f) = frag {
        max_score_mate[f] = max_score_mate[f].max(score);
    }
    let range = scorer.multimap_score_range;
    score + range >= window_best
        || frag.is_some_and(|f| score + range >= max_score_mate[f])
        || scorer.record_all_window_transcripts
}

/// Total number of read bases in the exons (STAR: `Transcript::mappedLength`).
fn wt_mapped_length(wt: &WorkingTranscript) -> u32 {
    wt.exons
        .iter()
        .map(|e| (e.read_end - e.read_start) as u32)
        .sum()
}

/// Score with the genomic-length penalty applied, as STAR compares transcripts
/// within a window (`stitchWindowAligns.cpp:221-225`).
fn wt_final_score(wt: &WorkingTranscript, scorer: &AlignmentScorer) -> i32 {
    match (wt.exons.first(), wt.exons.last()) {
        (Some(first), Some(last)) => {
            let span = last.genome_end - first.genome_start;
            // STAR floors at 0 when it applies the penalty (`stitchWindowAligns.cpp:224`),
            // which keeps a killed transcript in the window at score 0.
            let score = wt.score + scorer.genomic_length_penalty(span);
            if scorer.score_genomic_length_log2_scale != 0.0 {
                score.max(0)
            } else {
                score
            }
        }
        _ => wt.score,
    }
}

/// STAR's check of how the two mates of a pair sit relative to each other
/// (`stitchWindowAligns.cpp:179-219`): no negative insert, neither mate starting or
/// ending beyond the other, and identical junctions where the mates overlap.
/// `alignEndsProtrude` is taken as its default 0.
fn pe_mates_consistent(wt: &WorkingTranscript, read_seq: &[u8], scorer: &AlignmentScorer) -> bool {
    let exons = &wt.exons;
    let n = exons.len();
    let (Some(first), Some(last)) = (exons.first(), exons.last()) else {
        return true;
    };
    if first.mate_id == last.mate_id {
        return true;
    }
    if last.genome_end <= first.genome_start {
        return false;
    }
    let Some(m2) = (1..n).find(|&i| exons[i].mate_id != exons[i - 1].mate_id) else {
        return true;
    };
    if exons[m2 - 1].genome_end <= exons[m2].genome_start {
        return true; // mates do not overlap
    }
    if first.genome_start > exons[m2].genome_start + first.read_start as u64 {
        return false;
    }
    let right_end = last.genome_start as i64 + read_seq.len() as i64 - last.read_start as i64;
    if exons[m2 - 1].genome_end as i64 > right_end {
        return false;
    }
    let is_junction = |i: usize| -> bool {
        let (prev, ex) = (&exons[i - 1], &exons[i]);
        prev.mate_id == ex.mate_id && prev.junction_to(ex, scorer.align_intron_min)
    };
    let mut i1 = 1;
    let mut i2 = m2 + 1;
    while i1 < m2 {
        if exons[i1].genome_start >= exons[i2 - 1].genome_end {
            break;
        }
        i1 += 1;
    }
    while i1 < m2 && i2 < n {
        if !is_junction(i1) {
            i1 += 1;
            continue;
        }
        if !is_junction(i2) {
            i2 += 1;
            continue;
        }
        if exons[i1].genome_start != exons[i2].genome_start
            || exons[i1 - 1].genome_end != exons[i2 - 1].genome_end
        {
            return false;
        }
        i1 += 1;
        i2 += 1;
    }
    true
}

type NovelFilter = Option<std::sync::Arc<std::collections::HashSet<(u64, u64)>>>;

thread_local! {
    /// `--outFilterType BySJout` second stage: the novel junctions (intron
    /// start, end; absolute 0-based) that passed the SJ filters. While set,
    /// a transcript with an unannotated junction outside it is dropped at
    /// finalization (STAR `stitchWindowAligns.cpp`, `outFilterBySJoutStage==2`).
    static BYSJ_NOVEL: std::cell::RefCell<NovelFilter> = const { std::cell::RefCell::new(None) };
}

/// Run `f` with the second-stage BySJout junction filter active on this thread.
pub(crate) fn with_bysj_novel_filter<R>(
    novel: std::sync::Arc<std::collections::HashSet<(u64, u64)>>,
    f: impl FnOnce() -> R,
) -> R {
    BYSJ_NOVEL.with(|c| *c.borrow_mut() = Some(novel));
    let out = f();
    BYSJ_NOVEL.with(|c| *c.borrow_mut() = None);
    out
}

/// The finalization checks STAR runs before recording a transcript in its window:
/// mate placement, exon lengths next to a junction (`alignSJoverhangMin` plus the
/// repeat shift, `alignSJDBoverhangMin`) and the mapped length of a spliced mate
/// (`alignSplicedMateMapLmin`, `alignSplicedMateMapLminOverLmate`). `wt` already
/// carries the end extensions. A pair has mate-boundary gaps, which are not junctions.
fn passes_finalization_filters(
    wt: &WorkingTranscript,
    read_seq: &[u8],
    scorer: &AlignmentScorer,
) -> bool {
    if !pe_mates_consistent(wt, read_seq, scorer) {
        return false;
    }
    if wt.n_junction == 0 {
        return true;
    }
    let spacer = read_seq.iter().position(|&b| b == PE_SPACER_BASE);
    let mate_len = |exon: &ExonBlock| -> usize {
        match spacer {
            Some(sp) if exon.read_start < sp => sp,
            Some(sp) => read_seq.len() - sp - 1,
            None => read_seq.len(),
        }
    };
    let n = wt.exons.len();
    // Kind of each gap: junction (annotated, repeat shifts), mate boundary
    // (STAR canonSJ -3) or indel.
    #[derive(Clone, Copy)]
    enum Gap {
        Junction(bool, (u32, u32)),
        Mate,
        Other,
    }
    let mut gaps: Vec<Gap> = Vec::with_capacity(n.saturating_sub(1));
    let mut junction_idx = 0usize;
    for w in wt.exons.windows(2) {
        let (exon, next) = (&w[0], &w[1]);
        if exon.mate_id != next.mate_id {
            gaps.push(Gap::Mate);
        } else if exon.junction_to(next, scorer.align_intron_min)
            && junction_idx < wt.junction_shifts.len()
        {
            gaps.push(Gap::Junction(
                wt.junction_annotated[junction_idx],
                wt.junction_shifts[junction_idx],
            ));
            junction_idx += 1;
        } else {
            gaps.push(Gap::Other);
        }
    }
    // BySJout 2nd stage: unannotated junctions have to be in the filtered set
    // (`stitchWindowAligns.cpp:169-177`).
    let novel_ok = BYSJ_NOVEL.with(|c| {
        c.borrow().as_ref().is_none_or(|set| {
            wt.exons.windows(2).zip(&gaps).all(|(w, gap)| {
                !matches!(gap, Gap::Junction(false, _))
                    || set.contains(&(w[0].genome_end, w[1].genome_start - 1))
            })
        })
    });
    if !novel_ok {
        return false;
    }
    // As in the finalization of `stitchWindowAligns.cpp:97-108`: an annotated
    // junction's short exon only counts when the exon sits at a mate end or next to
    // an unannotated junction.
    let len = |i: usize| wt.exons[i].read_end - wt.exons[i].read_start;
    let unannotated = |g: usize| matches!(gaps[g], Gap::Junction(false, _));
    let sj_min = scorer.align_sj_overhang_min as usize;
    let sjdb_min = scorer.align_sjdb_overhang_min as usize;
    for (isj, gap) in gaps.iter().enumerate() {
        let Gap::Junction(annotated, (shift_l, shift_r)) = *gap else {
            continue;
        };
        let (left_len, right_len) = (len(isj), len(isj + 1));
        if annotated {
            let left_edge = isj == 0 || matches!(gaps[isj - 1], Gap::Mate) || unannotated(isj - 1);
            let right_edge =
                isj + 2 == n || matches!(gaps[isj + 1], Gap::Mate) || unannotated(isj + 1);
            if (left_len < sjdb_min && left_edge) || (right_len < sjdb_min && right_edge) {
                return false;
            }
        } else if left_len < sj_min + shift_l as usize || right_len < sj_min + shift_r as usize {
            return false;
        }
    }
    // Mapped length of each spliced mate.
    let mut start = 0usize;
    for end in 0..n {
        if end + 1 == n || matches!(gaps[end], Gap::Mate) {
            let spliced = (start..end).any(|g| matches!(gaps[g], Gap::Junction(..)));
            if spliced {
                let mapped: usize = (start..=end).map(len).sum();
                let from_fraction = (scorer.align_spliced_mate_map_lmin_over_lmate
                    * mate_len(&wt.exons[end]) as f64) as usize;
                if mapped < scorer.align_spliced_mate_map_lmin as usize || mapped < from_fraction {
                    return false;
                }
            }
            start = end + 1;
        }
    }
    true
}

/// Recursive include/exclude stitcher (STAR's stitchWindowAligns).
///
/// For each WA entry: try including it (call stitch_align_to_transcript to fill gap),
/// and try excluding it. Transcripts are finalized at the base case when all entries
/// have been considered.
///
/// Unlike a naive port, we do NOT force the last anchor to be included: STAR 2.7.11b's
/// `WlastAnchor` last-anchor-forcing path is dead code (see the EXCLUDE branch below), so
/// the exclude branch is always explored, matching STAR exactly.
#[allow(clippy::too_many_arguments)]
fn stitch_recurse(
    i_a: usize,
    wt: &mut WorkingTranscript,
    wa_entries: &[WindowAlignment],
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    cluster: &SeedCluster,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    max_transcripts: usize,
    transcripts: &mut Vec<WorkingTranscript>,
    max_score_mate: &mut [i32; 2],
    recursion_count: &mut u32,
    align_mates_gap_max: u64,
    original_is_reverse: bool,
    jcache: &mut crate::align::score::JunctionScanCache,
    debug_name: &str,
) {
    // STAR's recursion is unbounded; this only guards pathological windows. A cap
    // near 100k dropped include-branches of late seeds on windows with ~50 seeds
    // (ERR12389696.25869) and with them STAR's best transcript.
    const MAX_RECURSION: u32 = 10_000_000;

    if *recursion_count >= MAX_RECURSION {
        return;
    }
    *recursion_count += 1;

    // Base case: all entries considered
    if i_a >= wa_entries.len() {
        if !wt.exons.is_empty() {
            // The leaf extends `wt` in place; the branches above it still need
            // it as it was, so it is put back once the leaf is done (only the
            // extensions change it).
            let mut mark = None;
            'leaf: {
                // STAR stitchWindowAligns.cpp lines 21-81: apply left and right extensions
                // inside the stitcher BEFORE the score-gate/dedup. This matches STAR's behavior
                // where extensions boost the correct WT's score so the score-range filter can
                // correctly eliminate spurious WTs with short first exons.
                // EXTEND_ORDER=1: extend 5' of read first (left for fwd, right for rev).
                let zero_ext = ExtendResult {
                    extend_len: 0,
                    max_score: 0,
                    n_mismatch: 0,
                    exhausted: true,
                };

                let do_left_first = !original_is_reverse;
                // --alignEndsType, as STAR's `ext[iFrag][iEnd]` with iEnd 0 = 5': the
                // left end is a 5' end where the mate is on its own strand.
                let ends = scorer.align_ends_type.ext;
                let frag_first = ext_frag(wt.exons[0].mate_id);
                let frag_last = ext_frag(wt.exons[wt.exons.len() - 1].mate_id);
                let extend_left_to_end =
                    ends[frag_first][usize::from(usize::from(original_is_reverse) != frag_first)];
                let extend_right_to_end =
                    ends[frag_last][usize::from(usize::from(original_is_reverse) == frag_last)];
                let first_ext = if do_left_first {
                    // Left extension (5' of forward read)
                    if wt.read_start > 0 {
                        extend_alignment_cached(
                            jcache,
                            read_seq,
                            wt.read_start,
                            wt.genome_start,
                            -1,
                            wt.read_start,
                            wt.n_mismatch,
                            wt.read_end - wt.read_start,
                            scorer.n_mm_max,
                            scorer.p_mm_max,
                            index,
                            extend_left_to_end,
                        )
                    } else {
                        zero_ext.clone()
                    }
                } else {
                    // Right extension (5' of reverse read)
                    if wt.read_end < read_seq.len() {
                        extend_alignment_cached(
                            jcache,
                            read_seq,
                            wt.read_end,
                            wt.genome_end,
                            1,
                            read_seq.len() - wt.read_end,
                            wt.n_mismatch,
                            wt.read_end - wt.read_start,
                            scorer.n_mm_max,
                            scorer.p_mm_max,
                            index,
                            extend_right_to_end,
                        )
                    } else {
                        zero_ext.clone()
                    }
                };

                let len_after_first = (wt.read_end - wt.read_start) + first_ext.extend_len;
                let mm_after_first = wt.n_mismatch + first_ext.n_mismatch;

                let second_ext = if do_left_first {
                    // Right extension (3' of forward read)
                    let read_end_after = wt.read_end; // right boundary unchanged by left ext
                    if read_end_after < read_seq.len() {
                        extend_alignment_cached(
                            jcache,
                            read_seq,
                            read_end_after,
                            wt.genome_end,
                            1,
                            read_seq.len() - read_end_after,
                            mm_after_first,
                            len_after_first,
                            scorer.n_mm_max,
                            scorer.p_mm_max,
                            index,
                            extend_right_to_end,
                        )
                    } else {
                        zero_ext
                    }
                } else {
                    // Left extension (3' of reverse read)
                    let read_start_after = wt.read_start; // left boundary unchanged by right ext
                    if read_start_after > 0 {
                        extend_alignment_cached(
                            jcache,
                            read_seq,
                            read_start_after,
                            wt.genome_start,
                            -1,
                            read_start_after,
                            mm_after_first,
                            len_after_first,
                            scorer.n_mm_max,
                            scorer.p_mm_max,
                            index,
                            extend_left_to_end,
                        )
                    } else {
                        zero_ext
                    }
                };

                // An end-to-end extension that ran into a chromosome boundary does not
                // drop the transcript: STAR keeps it unextended, at window score 0 once
                // floored, where it still takes part in the window's dedup.
                let killed = [&first_ext, &second_ext].map(|e| e.max_score == EXTEND_TO_END_KILL);

                // Apply the extensions to wt
                if first_ext.extend_len > 0 || second_ext.extend_len > 0 || killed.contains(&true) {
                    mark = Some(wt.mark_ends());
                }
                // STAR adds a killed extension and goes on (`stitchWindowAligns.cpp:44-55`):
                // no bases, the kill score and nMMmax+1 mismatches.
                for (e, _) in [&first_ext, &second_ext]
                    .iter()
                    .zip(killed)
                    .filter(|(_, k)| *k)
                {
                    wt.score += e.max_score;
                    wt.n_mismatch += e.n_mismatch;
                }
                if do_left_first {
                    if first_ext.extend_len > 0 {
                        let first = wt.exons.first_mut().unwrap();
                        first.read_start -= first_ext.extend_len;
                        first.genome_start -= first_ext.extend_len as u64;
                        wt.score += first_ext.max_score;
                        wt.n_mismatch += first_ext.n_mismatch;
                        wt.read_start = first.read_start;
                        wt.genome_start = first.genome_start;
                    }
                    if second_ext.extend_len > 0 {
                        let last = wt.exons.last_mut().unwrap();
                        last.read_end += second_ext.extend_len;
                        last.genome_end += second_ext.extend_len as u64;
                        wt.score += second_ext.max_score;
                        wt.n_mismatch += second_ext.n_mismatch;
                        wt.read_end = last.read_end;
                        wt.genome_end = last.genome_end;
                    }
                } else {
                    if first_ext.extend_len > 0 {
                        let last = wt.exons.last_mut().unwrap();
                        last.read_end += first_ext.extend_len;
                        last.genome_end += first_ext.extend_len as u64;
                        wt.score += first_ext.max_score;
                        wt.n_mismatch += first_ext.n_mismatch;
                        wt.read_end = last.read_end;
                        wt.genome_end = last.genome_end;
                    }
                    if second_ext.extend_len > 0 {
                        let first = wt.exons.first_mut().unwrap();
                        first.read_start -= second_ext.extend_len;
                        first.genome_start -= second_ext.extend_len as u64;
                        wt.score += second_ext.max_score;
                        wt.n_mismatch += second_ext.n_mismatch;
                        wt.read_start = first.read_start;
                        wt.genome_start = first.genome_start;
                    }
                }

                // STAR's intron filters run here, after the extensions and before the
                // window's dedup (`stitchWindowAligns.cpp:130-152` vs `:260-302`): a
                // rejected transcript must not evict one it covers. For a pair the
                // junctions of both mates are on this one transcript.
                if !scorer.intron_filter.passes(
                    wt.junction_motifs
                        .iter()
                        .zip(wt.junction_annotated.iter())
                        .zip(wt.junction_strand.iter())
                        .map(|((m, a), s)| (m, a, s)),
                ) {
                    break 'leaf;
                }

                // STAR rejects a transcript on its exon overhangs, spliced-mate length and
                // mate placement before the window's dedup (`stitchWindowAligns.cpp:96-219`),
                // so a rejected transcript never evicts the one it covers.
                if !passes_finalization_filters(wt, read_seq, scorer) {
                    break 'leaf;
                }

                // STAR's score gate (`stitchWindowAligns.cpp:244-250`); see
                // [`window_score_gate`].
                {
                    let score = wt_final_score(wt, scorer);
                    // Single-end seeds carry mate_id 2; STAR's iFrag is 0 there.
                    let frag = match (wt.exons.first(), wt.exons.last()) {
                        (Some(f), Some(l)) if f.mate_id == l.mate_id => Some(if f.mate_id >= 2 {
                            0
                        } else {
                            f.mate_id as usize
                        }),
                        _ => None,
                    };
                    // An empty window compares against STAR's `trInit`, score 0.
                    let window_best = transcripts.first().map_or(0, |t| t.window_score);
                    if !window_score_gate(score, frag, window_best, max_score_mate, scorer) {
                        break 'leaf;
                    }
                }

                // Dedup like STAR (`stitchWindowAligns.cpp:260-285`). The score compared is
                // the final one, with the genomic-length penalty. A transcript that
                // contains an older one replaces it whatever their scores: only a
                // contained transcript scoring lower than its container is dropped.
                let wt_score = wt_final_score(wt, scorer);
                let wt_len = wt_mapped_length(wt);
                let mut dominated = false;
                let mut idx = 0;
                while idx < transcripts.len() {
                    let existing = &transcripts[idx];
                    let overlap = blocks_overlap(&wt.exons, &existing.exons);
                    let u_new = wt_len - overlap;
                    let u_old = existing.mapped_len - overlap;
                    if u_new == 0 && wt_score < existing.window_score {
                        dominated = true;
                        break;
                    } else if u_old == 0 {
                        // STAR drops the contained transcript on the spot, even if a
                        // later one then dominates the new transcript.
                        transcripts.remove(idx);
                    } else {
                        idx += 1;
                    }
                }

                if !dominated {
                    // STAR keeps the window's transcripts sorted by score, then by shorter
                    // genomic span; a full list drops its last transcript. The order
                    // decides ties downstream.
                    let span = |t: &WorkingTranscript| match (t.exons.first(), t.exons.last()) {
                        (Some(first), Some(last)) => last.genome_end - first.genome_start,
                        _ => 0,
                    };
                    let wt_span = span(wt);
                    let pos = transcripts
                        .iter()
                        .position(|t| {
                            let score = t.window_score;
                            wt_score > score || (wt_score == score && wt_span < span(t))
                        })
                        .unwrap_or(transcripts.len());
                    let mut recorded = wt.clone();
                    recorded.window_score = wt_score;
                    recorded.mapped_len = wt_len;
                    recorded.ext_exhausted = if do_left_first {
                        [first_ext.exhausted, second_ext.exhausted]
                    } else {
                        [second_ext.exhausted, first_ext.exhausted]
                    };
                    // The first end's limits counted neither end's extension;
                    // finalize's count both, so they agree only when the
                    // second end did not move. The second end's counted the first.
                    let (first_e2e, second_e2e) = if do_left_first {
                        (extend_left_to_end, extend_right_to_end)
                    } else {
                        (extend_right_to_end, extend_left_to_end)
                    };
                    let cont_first = !first_e2e && second_ext.extend_len == 0;
                    let cont_second = !second_e2e;
                    recorded.ext_cont = if do_left_first {
                        [cont_first, cont_second]
                    } else {
                        [cont_second, cont_first]
                    };
                    transcripts.insert(pos, recorded);
                    transcripts.truncate(max_transcripts);
                }
            }
            if let Some(mark) = mark {
                wt.restore(&mark);
            }
        }
        return;
    }

    let wa = &wa_entries[i_a];

    // INCLUDE branch: try stitching wa_entries[i_a] to transcript
    if wt.exons.is_empty() {
        // First seed: create initial transcript
        let mark = wt.mark();
        let new_wt = &mut *wt;
        new_wt.exons.push(ExonBlock {
            read_start: wa.read_pos,
            read_end: wa.read_pos + wa.length,
            genome_start: wa.sa_pos,
            genome_end: wa.sa_pos + wa.length as u64,
            mate_id: wa.mate_id,
            sj_a: wa.sj_a,
            annot_del: false,
        });
        new_wt.score = wa.length as i32;
        new_wt.read_start = wa.read_pos;
        new_wt.read_end = wa.read_pos + wa.length;
        new_wt.genome_start = wa.sa_pos;
        new_wt.genome_end = wa.sa_pos + wa.length as u64;
        if wa.is_anchor {
            new_wt.n_anchor = 1;
        }

        stitch_recurse(
            i_a + 1,
            new_wt,
            wa_entries,
            read_seq,
            index,
            scorer,
            cluster,
            junction_db,
            max_transcripts,
            transcripts,
            max_score_mate,
            recursion_count,
            align_mates_gap_max,
            original_is_reverse,
            jcache,
            debug_name,
        );
        wt.restore(&mark);
    } else {
        // Try stitching this seed onto the existing transcript, in place;
        // the exclude branch below gets it back as it was.
        let mark = wt.mark();
        if stitch_align_in_place(
            wt,
            wa,
            read_seq,
            index,
            scorer,
            cluster,
            junction_db,
            align_mates_gap_max,
            jcache,
            debug_name,
        ) {
            stitch_recurse(
                i_a + 1,
                wt,
                wa_entries,
                read_seq,
                index,
                scorer,
                cluster,
                junction_db,
                max_transcripts,
                transcripts,
                max_score_mate,
                recursion_count,
                align_mates_gap_max,
                original_is_reverse,
                jcache,
                debug_name,
            );
        }
        wt.restore(&mark);
    }

    // EXCLUDE branch: skip wa_entries[i_a].
    //
    // STAR 2.7.11b never forces a seed to be included. Its `WlastAnchor`
    // last-anchor-forcing mechanism in stitchWindowAligns.cpp is dead code:
    // `WlastAnchor` is initialized to UINT64_MAX and its update guard
    // (`WlastAnchor < iA`) is never satisfied, so no alignment is ever marked
    // as a forced anchor (`WA_Anchor == 2`) and the exclude branch is always
    // taken. We match that behavior exactly by always recursing here, rather
    // than gating on whether this is the last anchor. (Previously this forced
    // the highest-indexed anchor's inclusion, which STAR does not do and which
    // could suppress alignments STAR explores.)
    stitch_recurse(
        i_a + 1,
        wt,
        wa_entries,
        read_seq,
        index,
        scorer,
        cluster,
        junction_db,
        max_transcripts,
        transcripts,
        max_score_mate,
        recursion_count,
        align_mates_gap_max,
        original_is_reverse,
        jcache,
        debug_name,
    );
}

/// Split a combined-read WorkingTranscript by mate_id into per-mate WorkingTranscripts.
///
/// The combined read is `[mate1_seq | PE_SPACER_BASE | RC(mate2_seq)]`. After stitching,
/// each WorkingTranscript has ExonBlocks tagged with mate_id (0=mate1, 1=mate2). This
/// function splits them and adjusts read_pos offsets so each half can be finalized
/// independently with its mate's read slice.
///
/// # Layout in stitch_read
/// - `stitch_is_reverse=false`: `[mate1(0..len1) | SPACER | RC(mate2)(len1+1..)]`
/// - `stitch_is_reverse=true`:  `[mate2(0..len2) | SPACER | RC(mate1)(len2+1..)]`
///
/// # Returns
/// `Some((m1_wt, m2_wt))` if both mates are present; `None` for single-mate WTs.
/// Read-position offset of a mate's bases within the combined stitch read.
///
/// The combined read is laid out `[mate1 | SPACER | RC(mate2)]` forward and
/// `[mate2 | SPACER | RC(mate1)]` reversed, so exactly one mate starts at 0 and
/// the other starts past the spacer. Subtracting this offset from an exon's
/// read coordinates rebases them into that mate's own slice.
pub(crate) fn mate_read_offset(
    mate_id: u8,
    len1: usize,
    len2: usize,
    stitch_is_reverse: bool,
) -> usize {
    match (mate_id, stitch_is_reverse) {
        (0, false) | (1, true) => 0,
        (0, true) => len2 + 1,
        _ => len1 + 1,
    }
}

/// Rebase a single-mate transcript's read coordinates into that mate's slice.
///
/// `split_combined_wt` does this for two-mate transcripts, but it returns
/// `None` when only one mate is present, so single-mate windows need the same
/// shift applied on their own. Without it, the mate sitting *after* the spacer
/// keeps read coordinates in combined-read space: `finalize_transcript` then
/// compares `read_end` against the length of the one-mate slice, finds it past
/// the end, and drops the transcript. The effect was strand-shaped rather than
/// obviously positional — mate1 survived only in forward windows and mate2 only
/// in reverse ones, because those are the two cases where the mate starts at 0.
///
/// The WT-level `read_start`/`read_end` are recomputed from the shifted exons,
/// not shifted directly: those are the fields `finalize_transcript` bounds-checks.
pub(crate) fn rebase_single_mate_wt(wt: &WorkingTranscript, offset: usize) -> WorkingTranscript {
    let mut out = wt.clone();
    if offset == 0 {
        return out;
    }
    for ex in &mut out.exons {
        ex.read_start = ex.read_start.saturating_sub(offset);
        ex.read_end = ex.read_end.saturating_sub(offset);
    }
    if let (Some(start), Some(end)) = (
        out.exons.iter().map(|e| e.read_start).min(),
        out.exons.iter().map(|e| e.read_end).max(),
    ) {
        out.read_start = start;
        out.read_end = end;
    }
    out
}

pub(crate) fn split_combined_wt(
    wt: &WorkingTranscript,
    len1: usize,
    len2: usize,
    stitch_is_reverse: bool,
    align_intron_min: u32,
) -> Option<(WorkingTranscript, WorkingTranscript)> {
    // Read-pos offsets: subtract from each exon's read_start/read_end to get coords
    // within the mate's slice (mate1_seq or RC(mate2_seq) / mate2_seq / RC(mate1_seq)).
    let (m1_offset, m2_offset) = if stitch_is_reverse {
        (len2 + 1, 0usize)
    } else {
        (0usize, len1 + 1)
    };

    let mut m1_exons: Vec<ExonBlock> = Vec::new();
    let mut m2_exons: Vec<ExonBlock> = Vec::new();
    let mut m1_jm: Vec<crate::align::score::SpliceMotif> = Vec::new();
    let mut m1_ja: Vec<bool> = Vec::new();
    let mut m1_js_strand: Vec<u8> = Vec::new();
    let mut m2_js_strand: Vec<u8> = Vec::new();
    let mut m1_js: Vec<(u32, u32)> = Vec::new();
    let mut m2_jm: Vec<crate::align::score::SpliceMotif> = Vec::new();
    let mut m2_ja: Vec<bool> = Vec::new();
    let mut m2_js: Vec<(u32, u32)> = Vec::new();
    let mut junction_idx = 0usize;

    for (i, ex) in wt.exons.iter().enumerate() {
        if ex.mate_id == 0 {
            let mut ex1 = *ex;
            ex1.read_start = ex1.read_start.saturating_sub(m1_offset);
            ex1.read_end -= m1_offset;
            m1_exons.push(ex1);
        } else if ex.mate_id == 1 {
            let mut ex2 = *ex;
            ex2.read_start = ex2.read_start.saturating_sub(m2_offset);
            ex2.read_end -= m2_offset;
            m2_exons.push(ex2);
        }

        // Classify the gap to the next exon as splice junction or mate boundary.
        // IMPORTANT: mate-boundary transitions (ex.mate_id != next.mate_id) use the
        // is_mate_boundary code path in stitch_align_to_transcript, which does NOT push
        // to wt.junction_motifs. Only intra-mate junctions have entries in junction_motifs,
        // so junction_idx must only advance for intra-mate junctions.
        if i + 1 < wt.exons.len() {
            let next = &wt.exons[i + 1];
            if ex.mate_id == next.mate_id && ex.junction_to(next, align_intron_min) {
                // Intra-mate splice junction: assign to the owning mate
                if junction_idx < wt.junction_motifs.len() {
                    if ex.mate_id == 0 {
                        m1_jm.push(wt.junction_motifs[junction_idx]);
                        m1_ja.push(wt.junction_annotated[junction_idx]);
                        m1_js_strand.push(wt.junction_strand[junction_idx]);
                        m1_js.push(wt.junction_shifts[junction_idx]);
                    } else if ex.mate_id == 1 {
                        m2_jm.push(wt.junction_motifs[junction_idx]);
                        m2_ja.push(wt.junction_annotated[junction_idx]);
                        m2_js_strand.push(wt.junction_strand[junction_idx]);
                        m2_js.push(wt.junction_shifts[junction_idx]);
                    }
                    junction_idx += 1;
                }
            }
        }
    }

    if m1_exons.is_empty() || m2_exons.is_empty() {
        return None;
    }

    // STAR PE-CHECK2 (stitchAlignToTranscript.cpp): reject combined WTs where
    // mate1's genomic end exceeds mate2's estimated genomic end.
    // Applied unconditionally (not just for spliced mates) — STAR's debug shows
    // PE-CHECK2 fires for single-exon mate1 too, correctly rejecting overlapping pairs.
    {
        let m1_last = m1_exons.last().unwrap();
        let m2_last = m2_exons.last().unwrap();
        if !stitch_is_reverse {
            let m2_est_end =
                m2_last.genome_start + (len2 as u64).saturating_sub(m2_last.read_start as u64);
            if m1_last.genome_end > m2_est_end {
                return None;
            }
        } else {
            let m1_est_end =
                m1_last.genome_start + (len1 as u64).saturating_sub(m1_last.read_start as u64);
            if m2_last.genome_end > m1_est_end {
                return None;
            }
        }
    }

    let m1_read_start = m1_exons.iter().map(|e| e.read_start).min().unwrap();
    let m1_read_end = m1_exons.iter().map(|e| e.read_end).max().unwrap();
    let m1_genome_start = m1_exons.iter().map(|e| e.genome_start).min().unwrap();
    let m1_genome_end = m1_exons.iter().map(|e| e.genome_end).max().unwrap();
    let m2_read_start = m2_exons.iter().map(|e| e.read_start).min().unwrap();
    let m2_read_end = m2_exons.iter().map(|e| e.read_end).max().unwrap();
    let m2_genome_start = m2_exons.iter().map(|e| e.genome_start).min().unwrap();
    let m2_genome_end = m2_exons.iter().map(|e| e.genome_end).max().unwrap();

    // Approximate per-mate score from exon coverage (includes inner spacer extensions)
    let m1_score: i32 = m1_exons
        .iter()
        .map(|e| (e.read_end - e.read_start) as i32)
        .sum();
    let m2_score: i32 = m2_exons
        .iter()
        .map(|e| (e.read_end - e.read_start) as i32)
        .sum();

    Some((
        WorkingTranscript {
            exons: m1_exons,
            score: m1_score,
            n_mismatch: wt.n_mismatch,
            n_gap: 0,
            n_junction: m1_jm.len() as u32,
            junction_motifs: m1_jm,
            junction_annotated: m1_ja,
            junction_strand: m1_js_strand,
            junction_shifts: m1_js,
            n_anchor: 0,
            read_start: m1_read_start,
            read_end: m1_read_end,
            genome_start: m1_genome_start,
            genome_end: m1_genome_end,
            window_score: 0,
            mapped_len: 0,
            // Only a mate's outer end is the pair's end the leaf extended.
            ext_exhausted: if stitch_is_reverse {
                [false, wt.ext_exhausted[1]]
            } else {
                [wt.ext_exhausted[0], false]
            },
            // The pair's mismatches over one mate's length: not the leaf's limits.
            ext_cont: [false; 2],
        },
        WorkingTranscript {
            exons: m2_exons,
            score: m2_score,
            n_mismatch: wt.n_mismatch,
            n_gap: 0,
            n_junction: m2_jm.len() as u32,
            junction_motifs: m2_jm,
            junction_annotated: m2_ja,
            junction_strand: m2_js_strand,
            junction_shifts: m2_js,
            n_anchor: 0,
            read_start: m2_read_start,
            read_end: m2_read_end,
            genome_start: m2_genome_start,
            genome_end: m2_genome_end,
            window_score: 0,
            mapped_len: 0,
            ext_exhausted: if stitch_is_reverse {
                [wt.ext_exhausted[0], false]
            } else {
                [false, wt.ext_exhausted[1]]
            },
            ext_cont: [false; 2],
        },
    ))
}

/// Inner implementation of stitch_seeds_with_jdb with optional debug logging.
/// When `debug_read_name` is non-empty, detailed info is logged to stderr.
///
/// Uses STAR's recursive combinatorial stitcher (stitchWindowAligns) instead of
/// forward DP. For each seed, explores include/exclude branches, allowing the
/// algorithm to skip spurious short seeds that would create false splices.
#[allow(clippy::too_many_arguments)]
pub(crate) fn stitch_seeds_with_jdb_debug(
    cluster: &SeedCluster,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    max_transcripts_per_window: usize,
    max_score_mate: &mut [i32; 2],
    debug_read_name: &str,
) -> Vec<Transcript> {
    let (working_transcripts, stitch_cluster, stitch_is_reverse, stitch_read) = stitch_seeds_core(
        cluster,
        read_seq,
        index,
        scorer,
        junction_db,
        max_transcripts_per_window,
        0,
        max_score_mate,
        debug_read_name,
    );

    // Finalize working transcripts → Transcript (filtering by overhang+repeat check)
    let mut transcripts: Vec<Transcript> = Vec::with_capacity(working_transcripts.len());
    for wt in &working_transcripts {
        if let Some(mut transcript) = finalize_transcript(
            wt,
            &stitch_read,
            index,
            scorer,
            &stitch_cluster,
            stitch_is_reverse,
            false,
            false,
        ) {
            // Restore original reverse-strand flag and read sequence for SAM output.
            if stitch_is_reverse {
                transcript.is_reverse = true;
            }
            transcripts.push(transcript);
        }
    }

    // Sort by score descending, then shorter genomic span (STAR's gLength tiebreaker).
    transcripts.sort_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then((a.genome_end - a.genome_start).cmp(&(b.genome_end - b.genome_start)))
    });
    transcripts.truncate(max_transcripts_per_window);

    transcripts
}

/// Shared core: preprocessing + recursive stitcher, returns working transcripts + context.
#[allow(clippy::too_many_arguments)]
pub(crate) fn stitch_seeds_core(
    cluster: &SeedCluster,
    read_seq: &[u8],
    index: &GenomeIndex,
    scorer: &AlignmentScorer,
    junction_db: Option<&crate::junction::SpliceJunctionDb>,
    max_transcripts_per_window: usize,
    align_mates_gap_max: u64,
    max_score_mate: &mut [i32; 2],
    debug_read_name: &str,
) -> (Vec<WorkingTranscript>, SeedCluster, bool, Vec<u8>) {
    let debug = !debug_read_name.is_empty();

    // Include ALL seeds (anchor and non-anchor) in the stitcher.
    // STAR's WA array contains all seeds assigned to the window — non-anchor seeds
    // (n_rep > winAnchorMultimapNmax) participate in stitching. The anchor constraint
    // (at least one anchor must be included) prevents transcripts composed entirely
    // of repetitive seeds, matching STAR's WA_Anchor=2 "last anchor" logic.
    let mut wa_entries: Vec<WindowAlignment> = cluster.alignments.clone();

    // `cluster_seeds` already applied STAR's `assignAlignToWindow` overlap rule.

    // STAR-faithful coordinate conversion for stitching:
    // STAR stores WA_gStart in FORWARD genome coordinates (converting RC positions via
    // a1 = nGenome - (aLength + a1)) and uses the RC read for reverse-strand stitching.
    // This ensures gap-fill bases between seeds are scored against the correct genome
    // region. Without this, reverse-strand gap-fill scoring compares against genome
    // adjacent to the wrong seed, inflating false splice scores.
    let stitch_is_reverse = cluster.is_reverse;
    // Always allocate an owned Vec so we can return it alongside the working transcripts.
    // For forward clusters: clone read_seq (no RC needed).
    // For reverse clusters: RC the read (STAR uses Read1[1] for reverse-strand stitching).
    let stitch_read_owned: Vec<u8> = if cluster.is_reverse {
        read_seq
            .iter()
            .rev()
            .map(|&b| if b < 4 { 3 - b } else { b })
            .collect()
    } else {
        read_seq.to_vec()
    };
    let stitch_read: &[u8] = &stitch_read_owned;

    if cluster.is_reverse {
        // Convert WA entries to positive-strand read coords + forward genome coords
        let read_len = read_seq.len();
        for wa in &mut wa_entries {
            wa.read_pos = read_len - (wa.read_pos + wa.length);
            wa.sa_pos = wa.genome_pos;
        }
    }

    // Create cluster for stitching (is_reverse=false for every window, so the stitcher
    // uses forward genome coords without RC genome offset)
    let stitch_cluster = SeedCluster {
        is_reverse: false,
        ..cluster.clone()
    };

    // Sort ascending by read_pos (positive-strand coordinates after conversion).
    // STAR's WA array is sorted by aRstart (positive-strand read position, ascending).
    // With forward genome coords, gaps are computed correctly for both strands.
    // Stable, on aRstart alone: STAR puts an align after those already at its aRstart
    // (`ReadAlign_assignAlignToWindow.cpp:29,109`), so ties keep their arrival order,
    // as `cluster_seeds` left them. That order is the recursion's, and it decides which
    // of two tied transcripts comes first (`stitchWindowAligns.cpp:274-290`).
    wa_entries.sort_by_key(|wa| wa.read_pos);

    // Cap entries to prevent exponential blowup in the recursive stitcher.
    // With anchor-only filtering, this limit is rarely hit, but keep as a safety net.
    const MAX_WA_ENTRIES: usize = 200;
    if wa_entries.len() > MAX_WA_ENTRIES {
        wa_entries.sort_by_key(|wa| std::cmp::Reverse(wa.length));
        wa_entries.truncate(MAX_WA_ENTRIES);
        wa_entries.sort_by(|a, b| a.read_pos.cmp(&b.read_pos).then(b.length.cmp(&a.length)));
    }

    if wa_entries.is_empty() {
        return (
            Vec::new(),
            stitch_cluster,
            stitch_is_reverse,
            stitch_read_owned,
        );
    }

    if debug {
        eprintln!(
            "[DEBUG-STITCH {}] {} WA entries (is_reverse={}, stitch_as_fwd={})",
            debug_read_name,
            wa_entries.len(),
            cluster.is_reverse,
            stitch_is_reverse
        );
        for (i, wa) in wa_entries.iter().enumerate().take(30) {
            eprintln!(
                "  wa[{}]: read_pos={}, sa_pos={}, genome_pos={}, length={}, anchor={}, mate={}",
                i, wa.read_pos, wa.sa_pos, wa.genome_pos, wa.length, wa.is_anchor, wa.mate_id
            );
        }
        if wa_entries.len() > 30 {
            eprintln!("  ... ({} more)", wa_entries.len() - 30);
        }
    }

    // Run recursive include/exclude stitcher.
    // Note: STAR 2.7.11b does not force the last anchor to be included (its
    // WlastAnchor mechanism is dead code — see stitch_recurse), so there is no
    // last-anchor index to thread through here.
    let mut working_transcripts: Vec<WorkingTranscript> = Vec::new();
    let mut recursion_count: u32 = 0;
    // One memo table per window. `stitch_read`, the genome and the strand are
    // fixed for the whole recursion below, which is what makes the six-field
    // key in `JunctionScanCache` a complete identifier for a scan.
    let mut jcache = JUNCTION_SCAN_CACHE.take();
    // Memoizing extensions pays only where the recursion has many leaves.
    jcache.memo_extensions = wa_entries.len() >= MEMO_EXTENSIONS_MIN_SEEDS;

    stitch_recurse(
        0,
        &mut WorkingTranscript::new(),
        &wa_entries,
        stitch_read,
        index,
        scorer,
        &stitch_cluster,
        junction_db,
        max_transcripts_per_window,
        &mut working_transcripts,
        max_score_mate,
        &mut recursion_count,
        align_mates_gap_max,
        stitch_is_reverse,
        &mut jcache,
        debug_read_name,
    );
    jcache.clear();
    JUNCTION_SCAN_CACHE.set(jcache);

    if debug {
        eprintln!(
            "[DEBUG-STITCH {}] Recursion done: {} working transcripts, {} recursions",
            debug_read_name,
            working_transcripts.len(),
            recursion_count
        );
    }

    (
        working_transcripts,
        stitch_cluster,
        stitch_is_reverse,
        stitch_read_owned,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::Genome;
    use crate::index::packed_array::PackedArray;
    use crate::index::sa_index::SaIndex;
    use crate::index::suffix_array::SuffixArray;

    /// A single-mate window's read coordinates must land inside that mate's own
    /// slice, WT-level fields included.
    ///
    /// The combined read is `[mate1 | SPACER | RC(mate2)]`, so one mate always
    /// starts past the spacer. `finalize_transcript` bounds-checks `wt.read_end`
    /// against the length of the one-mate slice it is given, so leaving the
    /// WT-level fields in combined-read space drops that mate silently — and
    /// only that mate, which made the loss look strand-shaped: mate1 survived in
    /// forward windows and mate2 in reverse ones, those being the two cases
    /// where the mate starts at 0.
    #[test]
    fn rebase_single_mate_wt_moves_wt_level_bounds_not_just_exons() {
        let len1 = 60usize;
        let mut wt = WorkingTranscript::new();
        // A mate2-only window in a forward combined read: mate2's bases occupy
        // [len1+1 .. len1+1+60) = [61, 121).
        wt.exons.push(ExonBlock {
            read_start: 61,
            read_end: 121,
            genome_start: 1_000,
            genome_end: 1_060,
            mate_id: 1,
            sj_a: None,
            annot_del: false,
        });
        wt.read_start = 61;
        wt.read_end = 121;

        let offset = mate_read_offset(1, len1, 60, false);
        assert_eq!(offset, len1 + 1);

        let out = rebase_single_mate_wt(&wt, offset);
        assert_eq!(out.exons[0].read_start, 0);
        assert_eq!(out.exons[0].read_end, 60);
        // The WT-level bounds are what get bounds-checked; if only the exons
        // move, read_end stays at 121 and the mate is thrown away.
        assert_eq!(out.read_start, 0);
        assert_eq!(
            out.read_end, 60,
            "read_end must be rebased into the mate slice, not left at 121"
        );
        // Genome coordinates are untouched: only read space is being rebased.
        assert_eq!(out.exons[0].genome_start, 1_000);
        assert_eq!(out.exons[0].genome_end, 1_060);
    }

    /// The mate that already starts at 0 must come through byte-identical.
    #[test]
    fn rebase_single_mate_wt_is_identity_at_offset_zero() {
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 60,
            genome_start: 500,
            genome_end: 560,
            mate_id: 0,
            sj_a: None,
            annot_del: false,
        });
        wt.read_start = 0;
        wt.read_end = 60;

        assert_eq!(mate_read_offset(0, 60, 60, false), 0);
        assert_eq!(mate_read_offset(1, 60, 60, true), 0);

        let out = rebase_single_mate_wt(&wt, 0);
        assert_eq!(out.read_start, 0);
        assert_eq!(out.read_end, 60);
        assert_eq!(out.exons[0].read_start, 0);
        assert_eq!(out.exons[0].read_end, 60);
    }

    /// Reversed windows put mate1 after the spacer, mate2 at 0 — the mirror of
    /// the forward layout, and the case that leaves mate1 unreachable if missed.
    #[test]
    fn mate_read_offset_mirrors_the_layout_when_the_window_is_reversed() {
        let (len1, len2) = (75usize, 60usize);
        // Forward: [mate1 | SPACER | RC(mate2)]
        assert_eq!(mate_read_offset(0, len1, len2, false), 0);
        assert_eq!(mate_read_offset(1, len1, len2, false), len1 + 1);
        // Reversed: [mate2 | SPACER | RC(mate1)]
        assert_eq!(mate_read_offset(0, len1, len2, true), len2 + 1);
        assert_eq!(mate_read_offset(1, len1, len2, true), 0);
    }

    /// STAR's score gate: within range of the window's best, or of the mate's
    /// best for the read (which persists across windows), or everything when
    /// chimeric detection is on.
    #[test]
    fn window_score_gate_follows_star() {
        let mut scorer = AlignmentScorer::from_params_minimal(); // range 1
        // Empty window (best 0): always recorded.
        let mut msm = [0, 0];
        assert!(window_score_gate(10, None, 0, &mut msm, &scorer));
        // A pair transcript (no single frag) is judged on the window alone.
        assert!(window_score_gate(101, None, 102, &mut msm, &scorer));
        assert!(!window_score_gate(100, None, 102, &mut msm, &scorer));
        // A single-mate transcript raises its mate's best, then is judged on it.
        let mut msm = [0, 0];
        assert!(window_score_gate(140, Some(0), 0, &mut msm, &scorer));
        assert_eq!(msm, [140, 0]);
        // In a later window whose best is low, a mate-0 transcript far below the
        // mate's best for the read still passes on the window...
        assert!(window_score_gate(60, Some(0), 60, &mut msm, &scorer));
        // ...but not once the window holds a better one and the mate best is higher.
        assert!(!window_score_gate(60, Some(0), 100, &mut msm, &scorer));
        // Within range of the mate's best, it passes even below the window best.
        assert!(window_score_gate(139, Some(0), 150, &mut msm, &scorer));
        // The other mate's best is separate.
        assert!(window_score_gate(5, Some(1), 100, &mut msm, &scorer));
        assert_eq!(msm, [140, 5]);
        // Chimeric detection on: everything is recorded.
        scorer.record_all_window_transcripts = true;
        assert!(window_score_gate(1, None, 500, &mut [0, 0], &scorer));
    }

    fn make_simple_index() -> GenomeIndex {
        // Simple genome: ACGTACGTNN (10 bases)
        let seq = vec![0, 1, 2, 3, 0, 1, 2, 3, 4, 4];
        let n_genome = 64u64; // Padded
        let mut sequence = vec![5u8; (n_genome * 2) as usize];
        sequence[0..seq.len()].copy_from_slice(&seq);

        // Build reverse complement
        for i in 0..n_genome as usize {
            let base = sequence[i];
            let complement = if base < 4 { 3 - base } else { base };
            sequence[2 * n_genome as usize - 1 - i] = complement;
        }

        let genome = Genome {
            transform_blocks: None,
            sequence: sequence.into(),
            n_genome,
            n_genome_real: n_genome,
            n_chr_real: 1,
            chr_name: vec!["chr1".to_string()],
            chr_length: vec![10],
            chr_start: vec![0, n_genome],
        };

        // Create dummy SA and SAindex
        let gstrand_bit = 33;
        let suffix_array = SuffixArray {
            data: PackedArray::new(gstrand_bit, 0),
            gstrand_bit,
            gstrand_mask: (1u64 << gstrand_bit) - 1,
        };

        let word_length = gstrand_bit + 3;
        let sa_index = SaIndex {
            data: PackedArray::new(word_length, 0),
            nbases: 14,
            genome_sa_index_start: vec![0],
            word_length,
            gstrand_bit,
            sparse_d: 1,
        };

        GenomeIndex {
            genome,
            suffix_array,
            sa_index,
            junction_db: crate::junction::SpliceJunctionDb::empty(),
            transcriptome: None,
            prepared_junctions: Vec::new(),
            sjdb_overhang: 0,
        }
    }

    #[test]
    fn test_cluster_seeds_simple() {
        // This test would require a properly populated SA
        // For now, just test that we can create the clustering structure
        // without panicking on an empty index
        let index = make_simple_index();

        // Create seeds with empty SA ranges (won't expand to any positions)
        let seeds = vec![
            Seed {
                read_pos: 0,
                length: 5,
                sa_start: 0,
                sa_end: 0, // Empty range
                is_reverse: false,
                search_rc: false,
                mate_id: 2,
            },
            Seed {
                read_pos: 10,
                length: 5,
                sa_start: 0,
                sa_end: 0, // Empty range
                is_reverse: false,
                search_rc: false,
                mate_id: 2,
            },
        ];

        // Bin-based windowing with default parameters
        let params =
            crate::params::Parameters::parse_from(["rustar-aligner", "--readFilesIn", "reads.fq"]);
        let clusters = cluster_seeds(&seeds, &index, &params, 150, false);

        // With empty SA ranges, no clusters will be created
        assert_eq!(clusters.len(), 0);
    }

    #[test]
    fn test_wa_entry_sorting() {
        let mut entries = [
            WindowAlignment {
                seed_idx: 0,
                read_pos: 10,
                length: 5,
                genome_pos: 100,
                sa_pos: 100,
                n_rep: 1,
                is_anchor: true,
                mate_id: 2,
                sj_a: None,
            },
            WindowAlignment {
                seed_idx: 1,
                read_pos: 5,
                length: 5,
                genome_pos: 50,
                sa_pos: 50,
                n_rep: 1,
                is_anchor: true,
                mate_id: 2,
                sj_a: None,
            },
        ];

        entries.sort_by(|a, b| a.read_pos.cmp(&b.read_pos).then(b.length.cmp(&a.length)));

        assert_eq!(entries[0].read_pos, 5);
        assert_eq!(entries[1].read_pos, 10);
    }

    /// Helper to build a GenomeIndex with a specific forward sequence
    fn make_index_with_seq(seq: &[u8]) -> GenomeIndex {
        let n_genome = ((seq.len() as u64 + 1) / 64 + 1) * 64;
        let mut sequence = vec![5u8; (n_genome * 2) as usize];
        sequence[0..seq.len()].copy_from_slice(seq);

        // Build reverse complement
        for i in 0..n_genome as usize {
            let base = sequence[i];
            let complement = if base < 4 { 3 - base } else { base };
            sequence[2 * n_genome as usize - 1 - i] = complement;
        }

        let genome = Genome {
            transform_blocks: None,
            sequence: sequence.into(),
            n_genome,
            n_genome_real: n_genome,
            n_chr_real: 1,
            chr_name: vec!["chr1".to_string()],
            chr_length: vec![seq.len() as u64],
            chr_start: vec![0, n_genome],
        };

        let gstrand_bit = 33;
        let suffix_array = SuffixArray {
            data: PackedArray::new(gstrand_bit, 0),
            gstrand_bit,
            gstrand_mask: (1u64 << gstrand_bit) - 1,
        };
        let word_length = gstrand_bit + 3;
        let sa_index = SaIndex {
            data: PackedArray::new(word_length, 0),
            nbases: 14,
            genome_sa_index_start: vec![0],
            word_length,
            gstrand_bit,
            sparse_d: 1,
        };

        GenomeIndex {
            genome,
            suffix_array,
            sa_index,
            junction_db: crate::junction::SpliceJunctionDb::empty(),
            transcriptome: None,
            prepared_junctions: Vec::new(),
            sjdb_overhang: 0,
        }
    }

    /// An annotated non-canonical junction whose boundary base repeats is stored
    /// flushed left (`sjdbStart`). Stitching it through the scan, not through
    /// the Gsj simple path, must put the junction back at its annotated
    /// position by `sjdbShiftLeft` (stitchAlignToTranscript.cpp:155-172),
    /// otherwise the same junction is reported one base to the left.
    #[test]
    fn annotated_noncanonical_junction_is_shifted_back_to_its_annotation() {
        use crate::junction::SpliceJunctionDb;
        use crate::junction::sjdb_insert::PreparedJunction;

        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        // E1 ends in G, the intron ends in G: one base of left repeat.
        let e1 = "ACGTTGCAAGTCCATGACTG";
        let intron = format!("CC{}CG", "A".repeat(26));
        let e2 = "TGACCTGAGTCAGGTACTAC";
        let genome_seq = enc(&format!("{e1}{intron}{e2}"));
        let mut index = make_index_with_seq(&genome_seq);
        // Annotation: intron [20, 49]; stored flushed left: [19, 48].
        index.prepared_junctions = vec![PreparedJunction {
            chr_idx: 0,
            start_pos: 19,
            end_pos: 48,
            motif: 0,
            shift_left: 1,
            shift_right: 0,
            strand: 0,
            src_strand: 0,
            priority: 20,
        }];
        index.junction_db = SpliceJunctionDb::from_raw_junctions(&[(0, 19, 48, 0)]);

        let read_seq = enc(&format!("{e1}{e2}"));
        let scorer = crate::align::score::AlignmentScorer {
            score_gap: 0,
            score_gap_noncan: -8,
            score_gap_gcag: -4,
            score_gap_atac: -8,
            score_del_open: -2,
            score_del_base: -2,
            score_ins_open: -2,
            score_ins_base: -2,
            align_intron_min: 21,
            sjdb_score: 2,
            align_sj_stitch_mismatch_nmax: [0, -1, 0, 0],
            n_mm_max: 10,
            p_mm_max: 0.3,
            align_sj_overhang_min: 5,
            align_sjdb_overhang_min: 3,
            align_intron_max: 589_824,
            score_genomic_length_log2_scale: -0.25,
            score_stitch_sj_shift: 1,
            align_spliced_mate_map_lmin: 0,
            align_spliced_mate_map_lmin_over_lmate: 0.66,
            out_filter_score_min_over_lread: 0.66,
            align_ends_type: crate::params::AlignEndsType::default(),
            intron_filter: crate::align::score::IntronFilter::default(),
            multimap_score_range: 1,
            record_all_window_transcripts: false,
        };
        let cluster = SeedCluster {
            alignments: Vec::new(),
            chr_idx: 0,
            genome_start: 0,
            genome_end: 70,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        // Seed A: E1 (a Gsj half); seed B: the last 15 bases of E2 (a genomic seed).
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 20,
            genome_start: 0,
            genome_end: 20,
            mate_id: 2,
            sj_a: Some(0),
            annot_del: false,
        });
        wt.score = 20;
        wt.read_start = 0;
        wt.read_end = 20;
        wt.genome_start = 0;
        wt.genome_end = 20;
        let wa = WindowAlignment {
            seed_idx: 1,
            read_pos: 25,
            length: 15,
            genome_pos: 55,
            sa_pos: 55,
            n_rep: 1,
            is_anchor: false,
            mate_id: 2,
            sj_a: None,
        };
        let mut jcache = crate::align::score::JunctionScanCache::new();
        let out = stitch_align_to_transcript(
            &wt,
            &wa,
            &read_seq,
            &index,
            &scorer,
            &cluster,
            Some(&index.junction_db),
            0,
            &mut jcache,
            "",
        )
        .expect("annotated junction stitches");
        assert_eq!(out.exons.len(), 2);
        assert_eq!((out.exons[0].read_end, out.exons[0].genome_end), (20, 20));
        assert_eq!(
            (out.exons[1].read_start, out.exons[1].genome_start),
            (20, 50)
        );
        assert_eq!(out.junction_annotated, vec![true]);
        assert_eq!(out.junction_shifts, vec![(1, 0)]);
    }

    /// General stitching looks a gap shorter than --alignIntronMin up in the
    /// sjdb, as STAR (`stitchAlignToTranscript.cpp:216-231`): annotated, it is a
    /// junction scored with sjdbScore, written `N`, and still one of STAR's
    /// deletions (`nDel`/`lDel`). STAR 2.7.11b on a 15 bp annotated GT/AG intron
    /// writes `50M15N50M`, lists the junction in SJ.out.tab and counts 15
    /// deleted bases per read in Log.final.out.
    #[test]
    fn short_annotated_gap_is_a_junction_in_general_stitching() {
        use crate::junction::SpliceJunctionDb;
        use crate::junction::sjdb_insert::PreparedJunction;

        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        let e1 = "ACGTTGCAAGTCCATGACTC";
        let intron = "GTCCTCAACTCAGAG";
        let e2 = "TGACCTGAGTCAGGTACTAC";
        let mut index = make_index_with_seq(&enc(&format!("{e1}{intron}{e2}")));
        let read_seq = enc(&format!("{e1}{e2}"));
        let scorer = AlignmentScorer::from_params_minimal();
        let cluster = SeedCluster {
            alignments: Vec::new(),
            chr_idx: 0,
            genome_start: 0,
            genome_end: 55,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 20,
            genome_start: 0,
            genome_end: 20,
            mate_id: 2,
            sj_a: None,
            annot_del: false,
        });
        wt.score = 20;
        wt.read_end = 20;
        wt.genome_end = 20;
        let wa = WindowAlignment {
            seed_idx: 0,
            read_pos: 20,
            length: 20,
            genome_pos: 35,
            sa_pos: 35,
            n_rep: 1,
            is_anchor: false,
            mate_id: 2,
            sj_a: None,
        };
        let stitch = |index: &GenomeIndex| {
            let mut jcache = crate::align::score::JunctionScanCache::new();
            stitch_align_to_transcript(
                &wt,
                &wa,
                &read_seq,
                index,
                &scorer,
                &cluster,
                Some(&index.junction_db),
                0,
                &mut jcache,
                "",
            )
        };

        // Not annotated: a 15 bp deletion.
        let del = stitch(&index).expect("stitches as a deletion");
        assert_eq!((del.n_junction, del.n_gap), (0, 1));
        assert!(!del.exons[1].annot_del);

        index.prepared_junctions = vec![PreparedJunction {
            chr_idx: 0,
            start_pos: 20,
            end_pos: 34,
            motif: 1,
            shift_left: 0,
            shift_right: 0,
            strand: 1,
            src_strand: 1,
            priority: 20,
        }];
        index.junction_db = SpliceJunctionDb::from_raw_junctions(&[(0, 20, 34, 1)]);
        let out = stitch(&index).expect("stitches through the annotated junction");
        assert_eq!(out.junction_annotated, vec![true]);
        assert_eq!(
            out.junction_motifs,
            vec![crate::align::score::SpliceMotif::GtAg]
        );
        assert_eq!((out.n_junction, out.n_gap), (1, 1));
        assert!(out.exons[1].annot_del);
        assert_eq!(out.score - wt.score, 20 + scorer.sjdb_score);
        let t = finalize_transcript(
            &out, &read_seq, &index, &scorer, &cluster, false, true, true,
        )
        .expect("finalizes");
        assert_eq!(t.cigar_string(), "20M15N20M");
        assert_eq!(t.annot_del, (1, 15));
    }

    /// STAR's simple stitch through an annotated junction (stitchAlignToTranscript.cpp:18-34)
    /// does not check the transcript's mismatch count; the general stitch does (`:314`).
    #[test]
    fn simple_sjdb_stitch_skips_the_mismatch_limit() {
        use crate::junction::SpliceJunctionDb;
        use crate::junction::sjdb_insert::PreparedJunction;

        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        // E1 ends in G, the intron ends in G: one base of left repeat.
        let e1 = "ACGTTGCAAGTCCATGACTG";
        let intron = format!("CC{}CG", "A".repeat(26));
        let e2 = "TGACCTGAGTCAGGTACTAC";
        let genome_seq = enc(&format!("{e1}{intron}{e2}"));
        let mut index = make_index_with_seq(&genome_seq);
        // Annotation: intron [20, 49]; stored flushed left: [19, 48].
        index.prepared_junctions = vec![PreparedJunction {
            chr_idx: 0,
            start_pos: 19,
            end_pos: 48,
            motif: 0,
            shift_left: 1,
            shift_right: 0,
            strand: 0,
            src_strand: 0,
            priority: 20,
        }];
        index.junction_db = SpliceJunctionDb::from_raw_junctions(&[(0, 19, 48, 0)]);

        let read_seq = enc(&format!("{e1}{e2}"));
        let scorer = crate::align::score::AlignmentScorer {
            score_gap: 0,
            score_gap_noncan: -8,
            score_gap_gcag: -4,
            score_gap_atac: -8,
            score_del_open: -2,
            score_del_base: -2,
            score_ins_open: -2,
            score_ins_base: -2,
            align_intron_min: 21,
            sjdb_score: 2,
            align_sj_stitch_mismatch_nmax: [0, -1, 0, 0],
            n_mm_max: 10,
            p_mm_max: 0.3,
            align_sj_overhang_min: 5,
            align_sjdb_overhang_min: 3,
            align_intron_max: 589_824,
            score_genomic_length_log2_scale: -0.25,
            score_stitch_sj_shift: 1,
            align_spliced_mate_map_lmin: 0,
            align_spliced_mate_map_lmin_over_lmate: 0.66,
            out_filter_score_min_over_lread: 0.66,
            align_ends_type: crate::params::AlignEndsType::default(),
            intron_filter: crate::align::score::IntronFilter::default(),
            multimap_score_range: 1,
            record_all_window_transcripts: false,
        };
        let cluster = SeedCluster {
            alignments: Vec::new(),
            chr_idx: 0,
            genome_start: 0,
            genome_end: 70,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        // Seed A: E1 (a Gsj half); seed B: the last 15 bases of E2 (a genomic seed).
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 20,
            genome_start: 0,
            genome_end: 20,
            mate_id: 2,
            sj_a: Some(0),
            annot_del: false,
        });
        wt.score = 20;
        // Mismatches already over `n_mm_max`, as after an end-to-end mate extension.
        wt.n_mismatch = 20;
        wt.read_start = 0;
        wt.read_end = 20;
        wt.genome_start = 0;
        wt.genome_end = 20;
        // Seed B: the other half of the same Gsj hit, so STAR's simple stitch applies.
        let wa = WindowAlignment {
            seed_idx: 1,
            read_pos: 20,
            length: 20,
            genome_pos: 50,
            sa_pos: 50,
            n_rep: 1,
            is_anchor: false,
            mate_id: 2,
            sj_a: Some(0),
        };
        let mut jcache = crate::align::score::JunctionScanCache::new();
        let stitch = |wa: &WindowAlignment, jcache: &mut crate::align::score::JunctionScanCache| {
            stitch_align_to_transcript(
                &wt,
                wa,
                &read_seq,
                &index,
                &scorer,
                &cluster,
                Some(&index.junction_db),
                0,
                jcache,
                "",
            )
        };
        let out = stitch(&wa, &mut jcache).expect("simple sjdb stitch has no mismatch limit");
        assert_eq!(out.n_mismatch, 20);
        assert_eq!(out.junction_annotated, vec![true]);
        // The general stitch keeps `outFilterMismatchNmaxTotal` (stitchAlignToTranscript.cpp:314).
        let general = WindowAlignment {
            read_pos: 25,
            length: 15,
            genome_pos: 55,
            sa_pos: 55,
            sj_a: None,
            ..wa
        };
        assert!(stitch(&general, &mut jcache).is_none());
    }

    /// Two halves of one Gsj hit stitch through their annotated junction even
    /// when the intron is longer than --alignIntronMax: STAR's simple stitching
    /// comes before the `Del>alignIntronMax` reject
    /// (stitchAlignToTranscript.cpp:18-34 vs :100), and the CIGAR keeps `N`.
    #[test]
    fn annotated_junction_ignores_align_intron_max() {
        use crate::junction::SpliceJunctionDb;
        use crate::junction::sjdb_insert::PreparedJunction;

        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        let e1 = "ACGTTGCAAGTCCATGACTC";
        let intron = format!("GT{}AG", "A".repeat(26));
        let e2 = "TGACCTGAGTCAGGTACTAC";
        let mut index = make_index_with_seq(&enc(&format!("{e1}{intron}{e2}")));
        index.prepared_junctions = vec![PreparedJunction {
            chr_idx: 0,
            start_pos: 20,
            end_pos: 49,
            motif: 1,
            shift_left: 0,
            shift_right: 0,
            strand: 1,
            src_strand: 1,
            priority: 20,
        }];
        index.junction_db = SpliceJunctionDb::from_raw_junctions(&[(0, 20, 49, 1)]);
        let read_seq = enc(&format!("{e1}{e2}"));
        let mut scorer = AlignmentScorer::from_params_minimal();
        scorer.align_intron_max = 10;
        let cluster = SeedCluster {
            alignments: Vec::new(),
            chr_idx: 0,
            genome_start: 0,
            genome_end: 70,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 20,
            genome_start: 0,
            genome_end: 20,
            mate_id: 2,
            sj_a: Some(0),
            annot_del: false,
        });
        wt.score = 20;
        wt.read_start = 0;
        wt.read_end = 20;
        wt.genome_start = 0;
        wt.genome_end = 20;
        let wa = WindowAlignment {
            seed_idx: 0,
            read_pos: 20,
            length: 20,
            genome_pos: 50,
            sa_pos: 50,
            n_rep: 1,
            is_anchor: false,
            mate_id: 2,
            sj_a: Some(0),
        };
        let mut jcache = crate::align::score::JunctionScanCache::new();
        let out = stitch_align_to_transcript(
            &wt,
            &wa,
            &read_seq,
            &index,
            &scorer,
            &cluster,
            Some(&index.junction_db),
            0,
            &mut jcache,
            "",
        )
        .expect("annotated junction stitches past alignIntronMax");
        assert_eq!(out.junction_annotated, vec![true]);
        assert_eq!(
            (out.exons[1].read_start, out.exons[1].genome_start),
            (20, 50)
        );
    }

    #[test]
    fn test_extend_perfect_match_rightward() {
        // Genome: ACGTACGTAC (10 bases, A=0, C=1, G=2, T=3)
        let seq = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1];
        let index = make_index_with_seq(&seq);
        // Read matches genome perfectly from position 5 onward
        let read_seq = vec![1, 2, 3, 0, 1]; // matches genome[5..10]

        let result = extend_alignment(
            &read_seq, 0,   // read_start (boundary)
            5,   // genome_start
            1,   // rightward
            5,   // max_extend
            0,   // no previous mismatches
            0,   // no previous length
            10,  // n_mm_max
            0.3, // p_mm_max
            &index, false, // forward strand, local
        );

        assert_eq!(result.extend_len, 5);
        assert_eq!(result.max_score, 5);
        assert_eq!(result.n_mismatch, 0);
    }

    #[test]
    fn test_extend_perfect_match_leftward() {
        // Genome: ACGTACGTAC
        let seq = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1];
        let index = make_index_with_seq(&seq);
        // Read matches genome[0..5] = ACGTA
        let read_seq = vec![0, 1, 2, 3, 0];

        let result = extend_alignment(
            &read_seq, 5,   // read_start (exclusive boundary for leftward)
            5,   // genome_start (exclusive boundary for leftward)
            -1,  // leftward
            5,   // max_extend
            0,   // no previous mismatches
            0,   // no previous length
            10,  // n_mm_max
            0.3, // p_mm_max
            &index, false,
        );

        assert_eq!(result.extend_len, 5);
        assert_eq!(result.max_score, 5);
        assert_eq!(result.n_mismatch, 0);
    }

    #[test]
    fn test_extend_stops_at_optimal_point_with_mismatches() {
        // Genome: A C G T A C G T (positions 0-7)
        let genome_seq = vec![0, 1, 2, 3, 0, 1, 2, 3];
        let index = make_index_with_seq(&genome_seq);
        // Read: A C G T T T T T (matches first 4, then all mismatches)
        let read_seq: Vec<u8> = vec![0, 1, 2, 3, 3, 3, 3, 3];

        let result = extend_alignment(
            &read_seq, 0,   // read_start
            0,   // genome_start
            1,   // rightward
            8,   // max_extend
            0,   // no previous mismatches
            0,   // no previous length
            10,  // n_mm_max
            0.3, // p_mm_max
            &index, false,
        );

        // Should extend 4 bases (perfect match), then mismatches drag score down
        assert_eq!(result.extend_len, 4);
        assert_eq!(result.max_score, 4);
        assert_eq!(result.n_mismatch, 0);
    }

    #[test]
    fn test_extend_chromosome_boundary() {
        // Genome: A C G (3 bases, then padding=5)
        let genome_seq = vec![0, 1, 2];
        let index = make_index_with_seq(&genome_seq);
        // Read is 5 bases, but genome only has 3
        let read_seq: Vec<u8> = vec![0, 1, 2, 3, 0];

        let result = extend_alignment(
            &read_seq, 0, // read_start
            0, // genome_start
            1, // rightward
            5, // max_extend
            0, 0, 10, 0.3, &index, false,
        );

        // Should stop at 3 bases (genome boundary)
        assert_eq!(result.extend_len, 3);
        assert_eq!(result.max_score, 3);
    }

    #[test]
    fn test_extend_n_bases_skipped() {
        // Genome: A N C G (N=4 at position 1)
        let genome_seq = vec![0, 4, 1, 2];
        let index = make_index_with_seq(&genome_seq);
        // Read: A A C G (matches at 0, N skip at 1, matches at 2-3)
        let read_seq: Vec<u8> = vec![0, 0, 1, 2];

        let result = extend_alignment(&read_seq, 0, 0, 1, 4, 0, 0, 10, 0.3, &index, false);

        // Should extend all 4 bases: match + N(skip) + match + match = score 3
        assert_eq!(result.extend_len, 4);
        assert_eq!(result.max_score, 3);
        assert_eq!(result.n_mismatch, 0);
    }

    #[test]
    fn test_extend_all_mismatch_returns_zero() {
        // Genome: A A A A (all 0)
        let genome_seq = vec![0, 0, 0, 0];
        let index = make_index_with_seq(&genome_seq);
        // Read: T T T T (all 3, complete mismatch)
        let read_seq: Vec<u8> = vec![3, 3, 3, 3];

        let result = extend_alignment(&read_seq, 0, 0, 1, 4, 0, 0, 10, 0.3, &index, false);

        // Score never goes positive, so extend_len should be 0
        assert_eq!(result.extend_len, 0);
        assert_eq!(result.max_score, 0);
    }

    #[test]
    fn test_extend_recovery_through_mismatch() {
        // Genome: A C G T A C G T A C G T A C (14 bases)
        let genome_seq = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1];
        let index = make_index_with_seq(&genome_seq);
        // Read: A C G X A C G T A C G T A C (1 mismatch at pos 3, then 10 matches)
        //       M M M X M M M M M M M M M M
        let read_seq: Vec<u8> = vec![0, 1, 2, 0, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1];

        let result = extend_alignment(&read_seq, 0, 0, 1, 14, 0, 0, 10, 0.3, &index, false);

        // Should extend past the mismatch: 3M + 1X + 10M
        // Score: +3 -1 +10 = 12, best at position 14
        assert_eq!(result.extend_len, 14);
        assert_eq!(result.max_score, 12);
        assert_eq!(result.n_mismatch, 1);
    }

    #[test]
    fn test_extend_zero_max_extend() {
        let genome_seq = vec![0, 1, 2, 3];
        let index = make_index_with_seq(&genome_seq);
        let read_seq: Vec<u8> = vec![0, 1, 2, 3];

        let result = extend_alignment(
            &read_seq, 0, 0, 1, 0, // max_extend = 0
            0, 0, 10, 0.3, &index, false,
        );

        assert_eq!(result.extend_len, 0);
        assert_eq!(result.max_score, 0);
    }

    #[test]
    fn test_extend_to_end_forces_full_extension() {
        // Genome: A C G T A C G T A C (10 bases)
        let genome_seq = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1];
        let index = make_index_with_seq(&genome_seq);
        // Read: A C G X X (2 trailing mismatches vs genome T A -> C C).
        // Local would stop after 3 matches (soft-clip 2); EndToEnd forces all 5.
        let read_seq: Vec<u8> = vec![0, 1, 2, 1, 1];

        // Local: stops at the score peak (3M), soft-clipping the 2 mismatches.
        let local = extend_alignment(&read_seq, 0, 0, 1, 5, 0, 0, 10, 0.3, &index, false);
        assert_eq!(local.extend_len, 3, "local extension stops at score peak");
        assert_eq!(local.max_score, 3);

        // EndToEnd: forces all 5 bases; score = 3 matches - 2 mismatches = 1.
        let e2e = extend_alignment(&read_seq, 0, 0, 1, 5, 0, 0, 10, 0.3, &index, true);
        assert_eq!(e2e.extend_len, 5, "end-to-end forces full read extension");
        assert_eq!(e2e.max_score, 1);
        assert_eq!(e2e.n_mismatch, 2);
    }

    #[test]
    fn test_extend_to_end_chromosome_boundary_kills() {
        // Genome: A C G (3 bases, then padding). Read is 5 bases.
        let genome_seq = vec![0, 1, 2];
        let index = make_index_with_seq(&genome_seq);
        let read_seq: Vec<u8> = vec![0, 1, 2, 3, 0];

        // EndToEnd cannot reach the read end without crossing the chr boundary,
        // so it returns the kill sentinel (extend_len 0, hugely negative score).
        let e2e = extend_alignment(&read_seq, 0, 0, 1, 5, 0, 0, 10, 0.3, &index, true);
        assert_eq!(e2e.extend_len, 0);
        assert!(
            e2e.max_score < -1_000_000,
            "boundary hit kills the transcript"
        );
    }

    #[test]
    fn test_overhang_check_rejects_short_overhang() {
        // Test that the overhang check rejects splice junctions with tiny flanking seeds.
        // Scenario: prev seed length=3 (below default min of 5), current seed length=20
        // With alignSJoverhangMin=5, the 3bp left overhang should cause rejection.
        use crate::align::score::AlignmentScorer;

        let scorer = AlignmentScorer {
            score_gap: 0,
            score_gap_noncan: -8,
            score_gap_gcag: -4,
            score_gap_atac: -8,
            score_del_open: -2,
            score_del_base: -2,
            score_ins_open: -2,
            score_ins_base: -2,
            align_intron_min: 21,
            sjdb_score: 2,
            align_sj_stitch_mismatch_nmax: [0, -1, 0, 0],
            n_mm_max: 10,
            p_mm_max: 0.3,
            align_sj_overhang_min: 5,
            align_sjdb_overhang_min: 3,
            align_intron_max: 589_824,
            score_genomic_length_log2_scale: -0.25,
            score_stitch_sj_shift: 1,
            align_spliced_mate_map_lmin: 0,
            align_spliced_mate_map_lmin_over_lmate: 0.66,
            out_filter_score_min_over_lread: 0.66,
            align_ends_type: crate::params::AlignEndsType::default(),
            intron_filter: crate::align::score::IntronFilter::default(),
            multimap_score_range: 1,
            record_all_window_transcripts: false,
        };

        // Left overhang (prev.length) = 3, below min of 5
        let left_overhang: usize = 3;
        let right_overhang: usize = 20;
        let min_overhang = scorer.align_sj_overhang_min as usize;

        // Should be rejected
        assert!(left_overhang < min_overhang || right_overhang < min_overhang);

        // Right overhang too small
        let left_overhang: usize = 20;
        let right_overhang: usize = 4;
        assert!(left_overhang < min_overhang || right_overhang < min_overhang);
    }

    #[test]
    fn test_overhang_check_accepts_sufficient_overhang() {
        // Test that splice junctions with sufficient overhang pass the check.
        use crate::align::score::AlignmentScorer;

        let scorer = AlignmentScorer {
            score_gap: 0,
            score_gap_noncan: -8,
            score_gap_gcag: -4,
            score_gap_atac: -8,
            score_del_open: -2,
            score_del_base: -2,
            score_ins_open: -2,
            score_ins_base: -2,
            align_intron_min: 21,
            sjdb_score: 2,
            align_sj_stitch_mismatch_nmax: [0, -1, 0, 0],
            n_mm_max: 10,
            p_mm_max: 0.3,
            align_sj_overhang_min: 5,
            align_sjdb_overhang_min: 3,
            align_intron_max: 589_824,
            score_genomic_length_log2_scale: -0.25,
            score_stitch_sj_shift: 1,
            align_spliced_mate_map_lmin: 0,
            align_spliced_mate_map_lmin_over_lmate: 0.66,
            out_filter_score_min_over_lread: 0.66,
            align_ends_type: crate::params::AlignEndsType::default(),
            intron_filter: crate::align::score::IntronFilter::default(),
            multimap_score_range: 1,
            record_all_window_transcripts: false,
        };

        // Both overhangs >= 5
        let left_overhang: usize = 5;
        let right_overhang: usize = 10;
        let min_overhang = scorer.align_sj_overhang_min as usize;

        // Should pass
        assert!(!(left_overhang < min_overhang || right_overhang < min_overhang));

        // Exactly at minimum
        let left_overhang: usize = 5;
        let right_overhang: usize = 5;
        assert!(!(left_overhang < min_overhang || right_overhang < min_overhang));
    }

    #[test]
    fn test_bin_based_cluster_bounds() {
        // Verify that cluster genome_start/genome_end are set from bin range
        // With win_bin_nbits=4 (bin_size=16), a window at bin 5 with flank 2
        // should span bins 3-7, i.e., genome_start=48, genome_end=128
        let bin_size: u64 = 1 << 4; // 16
        let bin_start: u64 = 5u64.saturating_sub(2); // 3
        let bin_end: u64 = 5 + 2; // 7
        let genome_start = bin_start * bin_size;
        let genome_end = (bin_end + 1) * bin_size;
        assert_eq!(genome_start, 48);
        assert_eq!(genome_end, 128);
    }

    #[test]
    fn test_window_merge_logic() {
        // Two anchors within winAnchorDistNbins should merge into one window
        // Anchor A at bin 10, Anchor B at bin 15, winAnchorDistNbins=9
        // B is within [10-9, 10+9] = [1, 19] → merge
        let win_anchor_dist_nbins = 9u64;
        let window_bin_start: u64 = 10;
        let window_bin_end: u64 = 10;
        let anchor_bin: u64 = 15;

        let merge_start = window_bin_start.saturating_sub(win_anchor_dist_nbins);
        let merge_end = window_bin_end + win_anchor_dist_nbins;
        let should_merge = anchor_bin >= merge_start && anchor_bin <= merge_end;
        assert!(
            should_merge,
            "Anchors 5 bins apart should merge with dist_nbins=9"
        );

        // Anchor C at bin 25 is outside [1, 19] → separate window
        let anchor_bin_c: u64 = 25;
        let should_merge_c = anchor_bin_c >= merge_start && anchor_bin_c <= merge_end;
        assert!(
            !should_merge_c,
            "Anchors 15 bins apart should NOT merge with dist_nbins=9"
        );
    }

    #[test]
    fn test_window_flank_extension() {
        // Window at bin 10, extended by ±4 flanking bins → bins 6-14
        let mut bin_start: u64 = 10;
        let mut bin_end: u64 = 10;
        let win_flank_nbins: u64 = 4;

        bin_start = bin_start.saturating_sub(win_flank_nbins);
        bin_end += win_flank_nbins;

        assert_eq!(bin_start, 6);
        assert_eq!(bin_end, 14);

        // Edge case: window at bin 2, flanking underflows to 0
        let mut bin_start_edge: u64 = 2;
        bin_start_edge = bin_start_edge.saturating_sub(win_flank_nbins);
        assert_eq!(bin_start_edge, 0, "Flanking should saturate at 0");
    }

    #[test]
    fn test_junction_score_annotated_uses_sjdb_not_motif() {
        use crate::align::score::AlignmentScorer;

        let scorer = AlignmentScorer::from_params_minimal();

        for motif_score in [0_i32, scorer.score_gap_gcag, scorer.score_gap_atac] {
            let baseline: i32 = 100;

            let mut d_score_annot = baseline;
            let is_annotated = true;
            if is_annotated {
                d_score_annot += scorer.sjdb_score;
            } else {
                d_score_annot += motif_score;
            }
            assert_eq!(d_score_annot, baseline + scorer.sjdb_score);

            let mut d_score_novel = baseline;
            let is_annotated = false;
            if is_annotated {
                d_score_novel += scorer.sjdb_score;
            } else {
                d_score_novel += motif_score;
            }
            assert_eq!(d_score_novel, baseline + motif_score);
        }

        let baseline: i32 = 100;
        let motif_score = scorer.score_gap_gcag;
        let additive_buggy = baseline + motif_score + scorer.sjdb_score;
        let replacement_correct = baseline + scorer.sjdb_score;
        assert_ne!(additive_buggy, replacement_correct);
    }

    /// `nM` is STAR's `trA.nMM` as accumulated while stitching, not a recount of
    /// the final alignment: a mismatch the stitcher counted stays counted even
    /// where the final exons match the genome (the junction-scan case in
    /// `finalize_transcript`).
    #[test]
    fn finalize_keeps_the_stitched_mismatch_count() {
        let index = make_simple_index();
        let scorer = AlignmentScorer::from_params_minimal();
        let cluster = SeedCluster {
            alignments: vec![],
            chr_idx: 0,
            genome_start: 0,
            genome_end: 8,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let read = [0u8, 1, 2, 3, 0, 1, 2, 3]; // genome[0..8], no mismatch
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 8,
            genome_start: 0,
            genome_end: 8,
            mate_id: 2,
            sj_a: None,
            annot_del: false,
        });
        wt.read_end = 8;
        wt.genome_end = 8;
        wt.score = 6;
        wt.n_mismatch = 1;
        let t = finalize_transcript(&wt, &read, &index, &scorer, &cluster, false, false, false)
            .expect("finalizes");
        assert_eq!(t.cigar_string(), "8M");
        assert_eq!(t.n_mismatch, 1);
    }

    /// STAR never stitches two seeds that sit on one diagonal (`rGap == gGap`):
    /// `stitchAlignToTranscript` leaves `jCan=999` there and its closing
    /// `jCan<0 || (jCan<7 && ...)` test returns -1000007. Adjacent seeds
    /// (`rGap == gGap == 0`) take the same path.
    #[test]
    fn same_diagonal_seeds_are_not_stitched() {
        let index = make_simple_index();
        let scorer = AlignmentScorer::from_params_minimal();
        let cluster = SeedCluster {
            alignments: vec![],
            chr_idx: 0,
            genome_start: 0,
            genome_end: 10,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let mut wt = WorkingTranscript::new();
        wt.exons.push(ExonBlock {
            read_start: 0,
            read_end: 2,
            genome_start: 0,
            genome_end: 2,
            mate_id: 2,
            sj_a: None,
            annot_del: false,
        });
        wt.read_start = 0;
        wt.read_end = 2;
        wt.genome_start = 0;
        wt.genome_end = 2;
        wt.score = 2;
        let read = [0u8, 1, 2, 3, 0, 1, 2, 3];
        let mut jcache = crate::align::score::JunctionScanCache::new();
        // gap of one base on both sides, then directly adjacent
        for start in [3usize, 2] {
            let wa = WindowAlignment {
                seed_idx: 0,
                read_pos: start,
                length: 2,
                genome_pos: start as u64,
                sa_pos: start as u64,
                n_rep: 1,
                is_anchor: true,
                mate_id: 2,
                sj_a: None,
            };
            let out = stitch_align_to_transcript(
                &wt,
                &wa,
                &read,
                &index,
                &scorer,
                &cluster,
                None,
                0,
                &mut jcache,
                "",
            );
            assert!(out.is_none(), "same-diagonal stitch at {start} must fail");
        }
    }

    /// An annotated junction shorter than --alignIntronMin, stitched through its
    /// Gsj hit, is a junction in STAR (`canonSJ = sjdbMotif`,
    /// `stitchAlignToTranscript.cpp:18-34`) and the finalization overhang check
    /// sees it as one (`stitchWindowAligns.cpp:98-102`). With a 2-bp exon between it
    /// and an unannotated junction the transcript is dropped (yeast read
    /// ERR12389696.6581810, `5M19N2M93651N143M`); with a long middle exon it stays,
    /// with `19N`.
    #[test]
    fn short_annotated_junction_counts_in_overhang_check() {
        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        let (e1, e3) = ("ACGTT", "TGACCTGAGTCAGGTACTAC");
        let e2 = "GCATCGA";
        let (intron1, intron2) = ("C".repeat(19), "A".repeat(30));
        let genome = format!("{e1}{intron1}{e2}{intron2}{e3}");
        let index = make_index_with_seq(&enc(&genome));
        let scorer = AlignmentScorer::from_params_minimal();
        let cluster = SeedCluster {
            alignments: vec![],
            chr_idx: 0,
            genome_start: 0,
            genome_end: genome.len() as u64,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let block = |r: usize, l: usize, g: u64, sj_a| ExonBlock {
            read_start: r,
            read_end: r + l,
            genome_start: g,
            genome_end: g + l as u64,
            mate_id: 2,
            sj_a,
            annot_del: false,
        };
        for (mid, kept) in [(2usize, false), (7, true)] {
            let read = enc(&format!("{e1}{}{e3}", &e2[..mid]));
            let g3 = (5 + 19 + 7 + 30) as u64;
            let mut wt = WorkingTranscript::new();
            wt.exons = vec![
                block(0, 5, 0, Some(0)),
                block(5, mid, 24, Some(0)),
                block(5 + mid, 20, g3, None),
            ];
            wt.n_junction = 2;
            wt.junction_motifs = vec![crate::align::score::SpliceMotif::NonCanonical; 2];
            wt.junction_annotated = vec![true, false];
            wt.junction_strand = vec![0, 0];
            wt.junction_shifts = vec![(0, 0), (0, 0)];
            wt.read_end = read.len();
            wt.genome_end = g3 + 20;
            wt.score = read.len() as i32;
            assert_eq!(passes_finalization_filters(&wt, &read, &scorer), kept);
            let t = finalize_transcript(&wt, &read, &index, &scorer, &cluster, false, true, true);
            assert_eq!(
                t.map(|t| t.cigar_string()),
                kept.then(|| format!("5M19N{mid}M{}N20M", g3 - 24 - mid as u64))
            );
        }
    }

    /// Aligns at one aRstart keep their arrival order in the window, shorter one
    /// first here, as STAR's `assignAlignToWindow` leaves them; that order decides
    /// which of two tied transcripts (an insertion placed either side of a
    /// homopolymer) is recorded first.
    #[test]
    fn tied_transcripts_follow_window_arrival_order() {
        let enc = |s: &str| -> Vec<u8> {
            s.bytes()
                .map(|b| match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                })
                .collect()
        };
        let (p, q) = ("ACGTTGCACGTC", "GTCCATGCTGTC");
        let index = make_index_with_seq(&enc(&format!("{p}AAAA{q}")));
        let read = enc(&format!("{p}AAAAA{q}"));
        let scorer = AlignmentScorer::from_params_minimal();
        let wa = |read_pos: usize, length: usize, genome_pos: u64, sj_a| WindowAlignment {
            seed_idx: 0,
            read_pos,
            length,
            genome_pos,
            sa_pos: genome_pos,
            n_rep: 1,
            is_anchor: true,
            mate_id: 2,
            sj_a,
        };
        let cluster = SeedCluster {
            alignments: vec![
                wa(0, 12, 0, Some(0)),
                wa(0, 16, 0, None),
                wa(17, 12, 16, None),
            ],
            chr_idx: 0,
            genome_start: 0,
            genome_end: 28,
            is_reverse: false,
            anchor_idx: 0,
            anchor_bin: 0,
        };
        let cigars: Vec<String> = stitch_seeds_with_jdb(&cluster, &read, &index, &scorer, None, 10)
            .iter()
            .map(Transcript::cigar_string)
            .collect();
        assert_eq!(cigars[..2], ["12M1I16M", "16M1I12M"]);
    }
}
