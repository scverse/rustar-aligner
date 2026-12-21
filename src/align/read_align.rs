/// Read alignment driver function
use crate::align::score::AlignmentScorer;
use crate::align::seed::Seed;
use crate::align::stitch::{
    PE_SPACER_BASE, cluster_seeds, finalize_transcript, split_combined_wt, stitch_seeds_core,
    stitch_seeds_with_jdb_debug,
};
use crate::align::transcript::Transcript;
use crate::error::Error;
use crate::index::GenomeIndex;
use crate::params::{MultimapperOrder, Parameters};
use crate::stats::{BestTr, UnmappedReason};
use std::hash::{DefaultHasher, Hash, Hasher};

/// Derive a deterministic per-read RNG seed from `run_rng_seed` + the read name.
///
/// STAR seeds `std::mt19937` once per chunk/thread (`runRNGseed*(iChunk+1)`),
/// then advances the state sequentially per read. rustar-aligner parallelises per-read
/// via rayon, so we instead fold the read name into the seed — this keeps tie
/// breaks reproducible regardless of thread count while still honoring the
/// user's `--runRNGseed` value.
pub(crate) fn per_read_seed(run_rng_seed: u64, read_name: &str) -> u64 {
    let mut hasher = DefaultHasher::new();
    read_name.hash(&mut hasher);
    run_rng_seed.wrapping_mul(hasher.finish().wrapping_add(1))
}
/// STAR's multimapper order and primary (`ReadAlign_multMapSelect.cpp` and the
/// `trBest` choice of `ReadAlign_stitchPieces.cpp`), default `--outMultimapperOrder
/// Old_2.4`. `items` arrive in window order (`trMult`), which is the order STAR writes
/// them in; the primary is `trBest`: the best score, then the shortest genomic span,
/// then the first window. With `--outSAMmultNmax` set, the best-scoring alignments are
/// first swapped to the top in window order and the first one is the primary.
///
/// On return each item's `output_rank` is its rank in STAR's output order (the `HI`
/// order of the genomic records, and the transcriptome order), and the primary is
/// `items[0]`.
fn mult_map_order<T>(
    items: &mut Vec<T>,
    score: impl Fn(&T) -> i32,
    g_length: impl Fn(&T) -> u64,
    output_rank: impl Fn(&mut T) -> &mut u32,
    mult_nmax_set: bool,
) {
    let Some(max_score) = items.iter().map(&score).max() else {
        return;
    };
    let primary = if mult_nmax_set {
        let mut n_best = 0;
        for i in 0..items.len() {
            if score(&items[i]) == max_score {
                items.swap(i, n_best);
                n_best += 1;
            }
        }
        0
    } else {
        (0..items.len())
            .filter(|&i| score(&items[i]) == max_score)
            .min_by_key(|&i| (g_length(&items[i]), i))
            .unwrap_or(0)
    };
    for (rank, item) in items.iter_mut().enumerate() {
        *output_rank(item) = rank as u32;
    }
    let best = items.remove(primary);
    items.insert(0, best);
}

/// Shuffle the prefix of `items` whose `score_fn` equals the first element's score.
///
/// Mirrors STAR's `ReadAlign_multMapSelect` / `funPrimaryAlignMark`: best-scoring
/// alignments are randomized so primary selection (index 0) is not biased by
/// upstream sort order. Non-tied elements are left alone.
fn shuffle_tied_prefix<T>(items: &mut [T], score_fn: impl Fn(&T) -> i32, seed: u64) {
    let Some(first) = items.first() else {
        return;
    };
    let best = score_fn(first);
    let tied = items.iter().take_while(|t| score_fn(t) == best).count();
    if tied < 2 {
        return;
    }
    crate::rng::shuffle_deterministic(&mut items[..tied], seed);
}

/// STAR's `nMatch`: aligned bases where the read equals the genome. Mismatches
/// and positions with an `N` on either side are not counted
/// (`extendAlign.cpp:35-41`, `stitchAlignToTranscript.cpp:68-87`), so this is
/// smaller than the aligned length whenever the alignment has a mismatch.
///
/// `read` is the read as it was sequenced; a reverse-strand transcript's CIGAR
/// walks its reverse complement.
fn star_n_match(t: &Transcript, read: &[u8], genome: &crate::genome::Genome) -> u32 {
    use noodles::sam::alignment::record::cigar::op::Kind;
    // Base `i` of the frame the CIGAR walks, without building the reverse
    // complement: this runs once per read.
    let frame = |i: usize| -> u8 {
        let b = if t.is_reverse {
            read.len().checked_sub(i + 1).and_then(|j| read.get(j))
        } else {
            read.get(i)
        };
        match b {
            Some(&b) if t.is_reverse && b < 4 => 3 - b,
            Some(&b) => b,
            None => 4,
        }
    };
    let (mut r, mut g) = (0usize, t.genome_start);
    let mut n = 0u32;
    for op in &t.cigar {
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for k in 0..len {
                    let rb = frame(r + k);
                    let gb = genome.get_base(g + k as u64).unwrap_or(4);
                    if rb < 4 && gb < 4 && rb == gb {
                        n += 1;
                    }
                }
                r += len;
                g += len as u64;
            }
            Kind::Insertion | Kind::SoftClip => r += len,
            Kind::Deletion | Kind::Skip => g += len as u64,
            _ => {}
        }
    }
    n
}

/// STAR's `rLength`: the sum of exon lengths, i.e. the aligned read bases
/// including mismatches. The denominator of `--outFilterMismatchNoverLmax`.
fn star_r_length(t: &Transcript) -> u32 {
    t.n_matched() as u32
}

/// Result of aligning a single read: (transcripts, chimeric_alignments, n_for_mapq, unmapped_reason)
pub type AlignReadResult = (
    Vec<Transcript>,
    Vec<crate::chimeric::ChimericAlignment>,
    usize,
    Option<UnmappedReason>,
    BestTr,
);

/// Paired-end alignment result
#[derive(Debug, Clone)]
pub struct PairedAlignment {
    /// Transcript for mate1
    pub mate1_transcript: Transcript,
    /// Transcript for mate2
    pub mate2_transcript: Transcript,
    /// Read positions for mate1 in transcript (start, end)
    pub mate1_region: (usize, usize),
    /// Read positions for mate2 in transcript (start, end)
    pub mate2_region: (usize, usize),
    /// Whether this is a proper pair (same chr, concordant orientation, distance)
    pub is_proper_pair: bool,
    /// Signed insert size (TLEN) - genomic distance between mate starts
    pub insert_size: i32,
    /// Combined pair score: sum of per-mate finalized scores (each includes genomic length penalty).
    /// Used for multi-mapper score-range ranking and mappedFilter quality check.
    pub combined_wt_score: i32,
    /// Rank in STAR's output order (`trMult`), as [`Transcript::output_rank`].
    pub output_rank: u32,
    /// For a pair converted from a `--peOverlapNbasesMin` merge: STAR's `nIns`, `lIns`,
    /// `nDel`, `lDel`, which it copies from the merged read, with `lDel=t.nDel`
    /// (ReadAlign_peOverlapMergeMap.cpp:255-258). `Log.final.out` counts these instead
    /// of the mates' CIGARs.
    pub merged_indels: Option<[u32; 4]>,
}

impl PairedAlignment {
    /// STAR's `gLength` of the pair, which breaks score ties for the primary
    /// (`trBest`): first exon start to last exon end in transcript order
    /// (`stitchWindowAligns.cpp:94`), mate 1 then mate 2 on the forward strand
    /// and mate 2 then mate 1 on the reverse. Not the pair's extent, which is
    /// longer when the mates overlap or protrude.
    pub fn star_g_length(&self) -> u64 {
        let (m1, m2) = (&self.mate1_transcript, &self.mate2_transcript);
        let (first, last) = if m1.is_reverse { (m2, m1) } else { (m1, m2) };
        last.genome_end.saturating_sub(first.genome_start)
    }
}

/// Result of paired-end alignment, covering all mapping outcomes.
#[derive(Debug, Clone)]
pub enum PairedAlignmentResult {
    /// Both mates mapped and paired successfully
    BothMapped(Box<PairedAlignment>),
    /// Only one mate mapped; rescue failed or was not attempted for the other
    HalfMapped {
        /// Transcript of the mapped mate
        mapped_transcript: Transcript,
        /// true = mate1 is the mapped mate, false = mate2 is mapped
        mate1_is_mapped: bool,
    },
}

impl PairedAlignmentResult {
    /// The score alignments of one read compete on: the pair's, or the single mate's.
    pub fn score(&self) -> i32 {
        match self {
            Self::BothMapped(pa) => pa.combined_wt_score,
            Self::HalfMapped {
                mapped_transcript, ..
            } => mapped_transcript.score,
        }
    }

    /// Rank in the output order (see [`mult_map_order`]).
    pub fn output_rank(&self) -> u32 {
        match self {
            Self::BothMapped(pa) => pa.output_rank,
            Self::HalfMapped {
                mapped_transcript, ..
            } => mapped_transcript.output_rank,
        }
    }

    fn output_rank_mut(&mut self) -> &mut u32 {
        match self {
            Self::BothMapped(pa) => &mut pa.output_rank,
            Self::HalfMapped {
                mapped_transcript, ..
            } => &mut mapped_transcript.output_rank,
        }
    }

    fn g_length(&self) -> u64 {
        match self {
            Self::BothMapped(pa) => pa.star_g_length(),
            Self::HalfMapped {
                mapped_transcript: t,
                ..
            } => t.genome_end - t.genome_start,
        }
    }

    /// The transcript of mate 1 and of mate 2, where that mate is aligned.
    fn mates(&self) -> [Option<&Transcript>; 2] {
        match self {
            Self::BothMapped(pa) => [Some(&pa.mate1_transcript), Some(&pa.mate2_transcript)],
            Self::HalfMapped {
                mapped_transcript,
                mate1_is_mapped: true,
            } => [Some(mapped_transcript), None],
            Self::HalfMapped {
                mapped_transcript,
                mate1_is_mapped: false,
            } => [None, Some(mapped_transcript)],
        }
    }
}

/// Align a read to the genome.
///
/// # Algorithm
/// 1. Find seeds (exact matches) using MMP search
/// 2. Cluster seeds by genomic proximity
/// 3. Stitch seeds within each cluster using DP
/// 4. Filter transcripts by quality thresholds
/// 5. Sort by score and limit to top N
/// 6. Detect chimeric alignments if enabled
///
/// # Arguments
/// * `read_seq` - Read sequence (encoded as 0=A, 1=C, 2=G, 3=T)
/// * `read_name` - Read name (needed for chimeric output)
/// * `index` - Genome index
/// * `params` - User parameters
///
/// # Returns
/// Tuple of (transcripts, chimeric alignments, n_for_mapq, unmapped_reason):
/// - transcripts: sorted by score (best first)
/// - chimeric alignments: sorted by score (best first)
/// - n_for_mapq: effective alignment count for MAPQ calculation (max of transcript count
///   and valid cluster count, to avoid undercounting from coordinate dedup on tandem repeats)
/// - unmapped_reason: `Some(reason)` if no alignments produced, `None` if mapped
pub fn align_read(
    read_seq: &[u8],
    read_name: &str,
    index: &GenomeIndex,
    params: &Parameters,
) -> Result<AlignReadResult, Error> {
    align_read_inner(read_seq, read_name, index, params, true, None)
}

/// [`align_read`] on seeds already found for this read (by a batched
/// [`Seed::find_seeds_frags`] over several reads, as `find_seeds` would).
pub fn align_read_seeded(
    read_seq: &[u8],
    read_name: &str,
    index: &GenomeIndex,
    params: &Parameters,
    seeds: Vec<Seed>,
) -> Result<AlignReadResult, Error> {
    align_read_inner(read_seq, read_name, index, params, true, Some(seeds))
}

/// `align_read` with or without STAR's `mappedFilter`. The `--peOverlapNbasesMin`
/// merged read is mapped without it: STAR runs only `mapOneRead` on it
/// (`ReadAlign_peOverlapMergeMap.cpp`) and filters once the alignments are back
/// in the paired frame.
fn align_read_inner(
    read_seq: &[u8],
    read_name: &str,
    index: &GenomeIndex,
    params: &Parameters,
    mapped_filter: bool,
    seeds: Option<Vec<Seed>>,
) -> Result<AlignReadResult, Error> {
    let debug_read = !params.read_name_filter.is_empty() && read_name == params.read_name_filter;

    // Step 1: Find seeds (seedMapMin from params)
    let seeds = match seeds {
        Some(seeds) => seeds,
        None => Seed::find_seeds(
            read_seq,
            index,
            params.seed_map_min,
            params,
            if debug_read { read_name } else { "" },
        )?,
    };

    if debug_read {
        let total_positions: usize = seeds.iter().map(|s| s.sa_end - s.sa_start).sum();
        eprintln!(
            "[DEBUG {}] Seeds: {} seeds, {} total SA positions, read_len={}",
            read_name,
            seeds.len(),
            total_positions,
            read_seq.len()
        );
        let n_lr = seeds.iter().filter(|s| !s.search_rc).count();
        let n_rl = seeds.iter().filter(|s| s.search_rc).count();
        eprintln!(
            "  {} seeds total: {} L→R (sparse), {} R→L (sparse)",
            seeds.len(),
            n_lr,
            n_rl
        );
        for (i, s) in seeds.iter().enumerate() {
            let n_loci = s.sa_end - s.sa_start;
            eprintln!(
                "  seed[{}]: read_pos={}, len={}, n_loci={}, search_rc={}, sa=[{},{})",
                i, s.read_pos, s.length, n_loci, s.search_rc, s.sa_start, s.sa_end
            );
        }
    }

    if seeds.is_empty() {
        if debug_read {
            eprintln!("[DEBUG {read_name}] No seeds found — unmapped");
        }
        return Ok((
            Vec::new(),
            Vec::new(),
            0,
            Some(UnmappedReason::Other),
            BestTr::default(),
        ));
    }

    // Step 2: Cluster seeds (STAR's bin-based windowing)
    // seed_per_window_nmax capacity eviction is handled inside cluster_seeds()
    let clusters = cluster_seeds(&seeds, index, params, read_seq.len(), debug_read);

    if debug_read {
        eprintln!(
            "[DEBUG {}] Clusters: {} clusters",
            read_name,
            clusters.len()
        );
        for (i, cluster) in clusters.iter().enumerate() {
            let chr_name = if cluster.chr_idx < index.genome.chr_name.len() {
                &index.genome.chr_name[cluster.chr_idx]
            } else {
                "unknown"
            };
            eprintln!(
                "  cluster[{}]: chr={}, is_reverse={}, seeds={}, anchor_bin={}",
                i,
                chr_name,
                cluster.is_reverse,
                cluster.alignments.len(),
                cluster.anchor_bin,
            );
            for (j, wa) in cluster.alignments.iter().enumerate() {
                let chr_pos = wa.genome_pos.saturating_sub(
                    if cluster.chr_idx < index.genome.chr_start.len() {
                        index.genome.chr_start[cluster.chr_idx]
                    } else {
                        0
                    },
                ) + 1; // 1-based
                eprintln!(
                    "    wa[{}]: read_pos={}, len={}, genome_pos={} ({}:{}), n_rep={}, is_anchor={}",
                    j,
                    wa.read_pos,
                    wa.length,
                    wa.genome_pos,
                    chr_name,
                    chr_pos,
                    wa.n_rep,
                    wa.is_anchor
                );
                if j >= 5 {
                    eprintln!(
                        "    ... ({} more WA entries)",
                        cluster.alignments.len() - j - 1
                    );
                    break;
                }
            }
        }
    }

    if clusters.is_empty() {
        if debug_read {
            eprintln!("[DEBUG {read_name}] No clusters — unmapped");
        }
        return Ok((
            Vec::new(),
            Vec::new(),
            0,
            Some(UnmappedReason::Other),
            BestTr::default(),
        ));
    }

    // Cap total clusters (alignWindowsPerReadNmax)
    let mut clusters = clusters;
    clusters.truncate(params.align_windows_per_read_nmax);

    // NOTE: STAR's winReadCoverageRelativeMin filter is long-reads-only
    // (#ifdef COMPILE_FOR_LONG_READS in stitchPieces.cpp). Standard STAR
    // does NOT filter clusters by seed coverage. Removed to match STAR.

    // Step 3: Stitch seeds within each cluster
    let mut scorer = AlignmentScorer::from_params(params);
    scorer.n_mm_max = params.mismatch_nmax_total(read_seq.len());
    let mut transcripts = Vec::new();
    // STAR's `trAll`: every window's transcripts, before any cross-window
    // dedup or filtering, which is what its chimeric detection reads.
    let mut chim_windows: Vec<Vec<crate::chimeric::WinTr>> = Vec::new();

    // Use junction DB for annotation-aware scoring if available
    let junction_db = if index.junction_db.is_empty() {
        None
    } else {
        Some(&index.junction_db)
    };

    // STAR's `maxScoreMate`: the best single-mate score seen so far for this
    // read, across windows, which the window score gate consults.
    let mut max_score_mate = [0i32; 2];
    for (ci, cluster) in clusters.iter().enumerate() {
        let debug_name = if debug_read { read_name } else { "" };
        let cluster_transcripts = stitch_seeds_with_jdb_debug(
            cluster,
            read_seq,
            index,
            &scorer,
            junction_db,
            params.align_transcripts_per_window_nmax,
            &mut max_score_mate,
            debug_name,
        );
        if debug_read {
            eprintln!(
                "[DEBUG {}] Cluster[{}]: {} transcripts from DP",
                read_name,
                ci,
                cluster_transcripts.len()
            );
            for (ti, t) in cluster_transcripts.iter().enumerate().take(5) {
                let chr_name = if t.chr_idx < index.genome.chr_name.len() {
                    &index.genome.chr_name[t.chr_idx]
                } else {
                    "unknown"
                };
                eprintln!(
                    "  transcript[{}]: chr={}:{}-{} ({}) score={} mm={} junctions={} cigar={}",
                    ti,
                    chr_name,
                    t.genome_start,
                    t.genome_end,
                    if t.is_reverse { "-" } else { "+" },
                    t.score,
                    t.n_mismatch,
                    t.n_junction,
                    t.cigar_string()
                );
            }
        }
        if params.chim_segment_min > 0 {
            chim_windows.push(
                cluster_transcripts
                    .iter()
                    .filter_map(|t| {
                        crate::chimeric::WinTr::single(
                            t,
                            u8::from(t.is_reverse),
                            0,
                            0,
                            read_seq.len(),
                        )
                    })
                    .collect(),
            );
        }
        transcripts.extend(cluster_transcripts);
    }

    // Step 4a: Deduplicate and score-range filter — BEFORE quality filters.
    // STAR order: multMapSelect (score-range) → mappedFilter (quality gates).
    // Doing quality filters first is wrong: it can remove the high-scoring primary,
    // leaving a lower-scoring secondary that then passes as the "best" alignment.

    // Deduplicate transcripts with identical genomic coordinates AND CIGAR,
    // PRESERVING discovery (window) order. STAR's primary tie-break falls back
    // to the earliest-discovered alignment, so we must not reorder here (the
    // old code sorted by coordinate, destroying that order).
    {
        // Keyed on the position, with the CIGARs of one position compared
        // directly: no CIGAR string is built per transcript.
        let mut firsts: rustc_hash::FxHashMap<(usize, u64, u64, bool), Vec<usize>> =
            rustc_hash::FxHashMap::default();
        let keep: Vec<bool> = transcripts
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let same = firsts
                    .entry((t.chr_idx, t.genome_start, t.genome_end, t.is_reverse))
                    .or_default();
                let dup = same.iter().any(|&j| transcripts[j].cigar == t.cigar);
                if !dup {
                    same.push(i);
                }
                !dup
            })
            .collect();
        let mut keep = keep.into_iter();
        transcripts.retain(|_| keep.next().unwrap_or(true));
    }

    // No transcript above score 0 leaves STAR's `trBest` at `trInit`: no window
    // (`ReadAlign_stitchPieces.cpp:344`). The merged mates are then not split
    // (`ReadAlign_peOverlapMergeMap.cpp:32`).
    if transcripts.iter().all(|t| t.score <= 0) {
        transcripts.clear();
    }

    // STAR's `trBest` (ReadAlign_stitchPieces.cpp), over the transcripts in window
    // order: greater score, or equal score and shorter genomic length. Its score
    // and mismatches go on the unmapped records.
    let mut best_in_order: Option<&Transcript> = None;
    for t in &transcripts {
        if best_in_order.is_none_or(|b| {
            t.score > b.score
                || (t.score == b.score
                    && t.genome_end - t.genome_start < b.genome_end - b.genome_start)
        }) {
            best_in_order = Some(t);
        }
    }
    let best_tr = best_in_order.map_or_else(BestTr::default, |t| BestTr {
        score: t.score,
        n_mm: t.n_mismatch,
    });

    // STAR's multMapSelect (ReadAlign_multMapSelect.cpp): score range, then the
    // output order and the primary. The merged mates skip the range: STAR splits
    // every window transcript back into mates (`ReadAlign_peOverlapMergeMap.cpp:276`).
    if mapped_filter && !transcripts.is_empty() {
        let max_score = transcripts.iter().map(|t| t.score).max().unwrap_or(0);
        let score_threshold = max_score - params.out_filter_multimap_score_range;
        transcripts.retain(|t| t.score >= score_threshold);
    }
    if params.out_multimapper_order == MultimapperOrder::Random {
        // Under Random, the tied top-score prefix is shuffled with a per-read seed
        // (deterministic per read, so thread-count invariant).
        transcripts.sort_by(|a, b| {
            b.score
                .cmp(&a.score)
                .then_with(|| a.n_junction.cmp(&b.n_junction))
                .then_with(|| a.chr_idx.cmp(&b.chr_idx))
                .then_with(|| a.genome_start.cmp(&b.genome_start))
                .then_with(|| a.is_reverse.cmp(&b.is_reverse))
        });
        shuffle_tied_prefix(
            &mut transcripts,
            |t| t.score,
            per_read_seed(params.run_rng_seed, read_name),
        );
        for (rank, t) in transcripts.iter_mut().enumerate() {
            t.output_rank = rank as u32;
        }
    } else {
        mult_map_order(
            &mut transcripts,
            |t| t.score,
            |t| t.genome_end - t.genome_start,
            |t| &mut t.output_rank,
            params.out_sam_mult_nmax >= 0,
        );
    }

    // Step 4: STAR's mappedFilter (`ReadAlign_mappedFilter.cpp`), which runs after
    // multMapSelect. It looks at the best transcript only and decides for the whole
    // read: too short (score or matched bases), then too many mismatches, then too
    // many loci. The intron filters are not here: STAR applies them per transcript
    // at stitch time, which is where they now run.
    let lread_m1 = (read_seq.len() as f64) - 1.0;
    let unmapped_by_filter = transcripts
        .first()
        .filter(|_| mapped_filter)
        .and_then(|best| {
            let n_match = star_n_match(best, read_seq, &index.genome);
            let r_length = star_r_length(best);
            if best.score < params.out_filter_score_min
                || best.score < (params.out_filter_score_min_over_lread * lread_m1) as i32
                || n_match < params.out_filter_match_nmin
                || n_match < (params.out_filter_match_nmin_over_lread * lread_m1) as u32
            {
                Some(UnmappedReason::TooShort)
            } else if best.n_mismatch > scorer.n_mm_max
                || f64::from(best.n_mismatch) / f64::from(r_length.max(1))
                    > params.out_filter_mismatch_nover_lmax
            {
                Some(UnmappedReason::TooManyMismatches)
            } else {
                None
            }
        });
    if debug_read {
        eprintln!("[DEBUG {read_name}] mappedFilter on trBest: {unmapped_by_filter:?}");
    }

    // Note: STAR sometimes finds 2 equivalent indel placements in homopolymer runs
    // via its recursive stitcher's seed exploration (NH=2 instead of NH=1 for ~5 reads).
    // Generating equivalents post-hoc causes more harm than good (41 false NH=2 vs 5 fixed).
    // The root cause is jR scanning placing insertions at different positions — fixing that
    // would be a better approach than post-hoc enumeration.

    // STAR's chimericDetection, which runs after multMapSelect/mappedFilter
    // whatever their outcome, over the window transcripts.
    let chimeric_alignments = if params.chim_segment_min > 0 {
        let read = crate::chimeric::ChimRead::new(
            read_seq,
            [read_seq.len(), 0],
            read_name,
            [read_seq, &[]],
        );
        crate::chimeric::chimeric_detection(chim_windows, &read, &index.genome, &scorer, params)
    } else {
        Vec::new()
    };

    // n_for_mapq = transcripts.len() after dedup and filtering.
    // Multi-transcript DP (Phase 16.10) produces multiple transcripts per window
    // for tandem repeats (e.g. rDNA), yielding correct NH → correct MAPQ.
    let mut n_for_mapq = transcripts.len();

    if debug_read {
        eprintln!(
            "[DEBUG {}] Final: {} transcripts, n_for_mapq={}",
            read_name,
            transcripts.len(),
            n_for_mapq
        );
        for (i, t) in transcripts.iter().enumerate() {
            let chr_name = if t.chr_idx < index.genome.chr_name.len() {
                &index.genome.chr_name[t.chr_idx]
            } else {
                "unknown"
            };
            eprintln!(
                "  FINAL[{}]: chr={}:{}-{} ({}) score={} mm={} junctions={} cigar={}",
                i,
                chr_name,
                t.genome_start,
                t.genome_end,
                if t.is_reverse { "-" } else { "+" },
                t.score,
                t.n_mismatch,
                t.n_junction,
                t.cigar_string()
            );
        }
    }

    // Too short and too many mismatches drop every alignment; too many loci is
    // reached only when the best alignment passed both (STAR's unmapType 1, 2, 3).
    let unmapped_reason = if transcripts.is_empty() {
        // No window kept a transcript: STAR's `nW==0`, counted as "other".
        Some(UnmappedReason::Other)
    } else if let Some(reason) = unmapped_by_filter {
        // Only too-many-loci carries a loci count to the stats; a read that
        // failed the quality gates is not counted as mapped anywhere.
        transcripts.clear();
        n_for_mapq = 0;
        Some(reason)
    } else if mapped_filter && transcripts.len() > params.out_filter_multimap_nmax as usize {
        // `n_for_mapq` already holds the loci count; drop the alignments.
        transcripts.clear();
        Some(UnmappedReason::TooManyLoci)
    } else {
        None
    };

    Ok((
        transcripts,
        chimeric_alignments,
        n_for_mapq,
        unmapped_reason,
        best_tr,
    ))
}

type PairedAlignResult = (
    Vec<PairedAlignmentResult>,
    Vec<crate::chimeric::ChimericAlignment>,
    usize,
    Option<UnmappedReason>,
    BestTr,
);

/// Align paired-end reads using STAR's combined-read approach.
///
/// # Algorithm
/// 1. Build combined read: [mate1_seq | PE_SPACER_BASE | RC(mate2_seq)]
/// 2. Seed each fragment (mate1_seq and RC(mate2_seq)) independently with per-fragment Nstart
/// 3. Tag seeds with mate_id (0=mate1, 1=mate2); adjust read_pos to combined-read coords
/// 4. Cluster and stitch combined seeds → WorkingTranscripts spanning both mates
/// 5. Split each WT by mate_id → finalize each half → pair
/// 6. Decision tree over pairs and single mates alike: dedup → score-range →
///    quality filter → TooManyLoci
///
/// # Arguments
/// * `mate1_seq` - First mate sequence (encoded)
/// * `mate2_seq` - Second mate sequence (encoded)
/// * `index` - Genome index
/// * `params` - Parameters (includes alignMatesGapMax)
///
/// # Returns
/// Tuple of (paired alignment results, n_for_mapq, unmapped_reason)
pub fn align_paired_read(
    mate1_seq: &[u8],
    mate2_seq: &[u8],
    read_name: &str,
    index: &GenomeIndex,
    params: &Parameters,
) -> Result<PairedAlignResult, Error> {
    align_paired_read_seeded(mate1_seq, mate2_seq, read_name, index, params, None)
}

/// STAR's combined read `mate1 + PE_SPACER_BASE + RC(mate2)`.
pub fn combined_pe_read(mate1_seq: &[u8], mate2_seq: &[u8]) -> Vec<u8> {
    let mut combined_read = Vec::with_capacity(mate1_seq.len() + 1 + mate2_seq.len());
    combined_read.extend_from_slice(mate1_seq);
    combined_read.push(PE_SPACER_BASE);
    combined_read.extend(
        mate2_seq
            .iter()
            .rev()
            .map(|&b| if b < 4 { 3 - b } else { b }),
    );
    combined_read
}

/// The two `Seed::find_seeds_frags` fragments of a pair's combined read
/// (`combined_pe_read`), in the order [`align_paired_read_seeded`] takes their seeds.
pub fn pe_seed_frags<'a>(
    combined_read: &'a [u8],
    len1: usize,
    debug_name: &'a str,
) -> [(&'a [u8], usize, &'a str, usize); 2] {
    let combined_len = combined_read.len();
    [
        (&combined_read[..len1], 0, debug_name, combined_len),
        (
            &combined_read[len1 + 1..],
            len1 + 1,
            debug_name,
            combined_len,
        ),
    ]
}

/// [`align_paired_read`] on the two mates' seeds already found (by a batched
/// `Seed::find_seeds_frags` over [`pe_seed_frags`] of several pairs).
pub fn align_paired_read_seeded(
    mate1_seq: &[u8],
    mate2_seq: &[u8],
    read_name: &str,
    index: &GenomeIndex,
    params: &Parameters,
    seeds: Option<[Result<Vec<Seed>, Error>; 2]>,
) -> Result<PairedAlignResult, Error> {
    let len1 = mate1_seq.len();
    let len2 = mate2_seq.len();

    let debug_pe = !params.read_name_filter.is_empty() && read_name == params.read_name_filter;
    let mut scorer = AlignmentScorer::from_params(params);
    scorer.n_mm_max = params.mismatch_nmax_total(len1 + len2);
    let junction_db = if index.junction_db.is_empty() {
        None
    } else {
        Some(&index.junction_db)
    };
    let debug_name: &str = if debug_pe { read_name } else { "" };

    // Build combined read: [mate1_seq | PE_SPACER_BASE | RC(mate2_seq)]
    // STAR ReadAlign_oneRead.cpp: Read1[0][readLength[0]] = MARK_FRAG_SPACER_BASE
    let combined_read = combined_pe_read(mate1_seq, mate2_seq);
    let combined_len = combined_read.len();

    // STAR-faithful per-fragment seeding: seed each mate fragment separately, then
    // merge into combined_read coords. STAR's qualitySplit() cuts the combined read
    // at the spacer, so Nstart/Lstart are per mate piece (e.g. 150bp → Nstart=4,
    // Lstart=37, starts={0,37,74,111}), NOT one 301bp piece (Nstart=7, with a
    // spurious start between the mates). The cap on the start spacing, though, is
    // computed from the whole combined read (`Lread`, ReadAlign_mapOneRead.cpp:41-42):
    // min(50, 1.0 × (Lread − 1)). With the mate's own length instead, a mate of 50
    // bases or fewer got an extra start that STAR never makes.
    let [m1, m2] = if let Some(seeds) = seeds {
        seeds
    } else {
        let mut mates = Seed::find_seeds_frags(
            &pe_seed_frags(&combined_read, len1, debug_name),
            index,
            params.seed_map_min,
            params,
        )
        .into_iter();
        [mates.next().unwrap(), mates.next().unwrap()]
    };
    let mut combined_seeds = m1?;
    let mut m2_seeds = m2?;
    for s in &mut m2_seeds {
        s.read_pos += len1 + 1;
    }
    combined_seeds.extend(m2_seeds);
    // mate_id: positions 0..len1 → mate1(0); positions len1+1.. → RC(mate2)(1).
    for s in &mut combined_seeds {
        s.mate_id = u8::from(s.read_pos >= len1);
    }

    // Cluster combined seeds using the combined read length
    let clusters = cluster_seeds(&combined_seeds, index, params, combined_len, debug_pe);

    // Combined score threshold: use len1+len2 as denominator
    let combined_score_threshold =
        (params.out_filter_score_min_over_lread * (len1 + len2) as f64) as i32;

    // Pairs and single-mate alignments in one list, in window order: they compete
    // for the score range, the primary and NH alike.
    let mut alignments: Vec<PairedAlignmentResult> = Vec::new();
    // STAR's `trAll` for chimeric detection: per window, the combined-read
    // transcripts — whole pairs and single mates alike.
    let mut chim_windows: Vec<Vec<crate::chimeric::WinTr>> = Vec::new();
    let chim_on = params.chim_segment_min > 0;
    // Whether any window kept a transcript. STAR counts a read with none as
    // "other" (`nW==0`), not "too short"; a pair our pairing step later
    // rejects still counts, since STAR's `trAll` has it.
    let mut any_transcript = false;
    // STAR's `trBest` over every window transcript, pairs and single mates alike
    // (higher score wins; the first one on a tie): its score and mismatches go on
    // the unmapped records.
    let mut best_tr: Option<(BestTr, u64)> = None;
    let mut pe_overlap_replaced = false;
    let mut note_best = |score: i32, n_mm: u32, g_length: u64| {
        // STAR (ReadAlign_stitchPieces.cpp): greater score, or equal score and
        // shorter genomic length.
        if best_tr.is_none_or(|(b, gl)| score > b.score || (score == b.score && g_length < gl)) {
            best_tr = Some((BestTr { score, n_mm }, g_length));
        }
    };

    // Stitch combined clusters, split WTs by mate_id, finalize each half
    // STAR's `maxScoreMate`, per read across windows (see align_read).
    let mut max_score_mate = [0i32; 2];
    for cluster in clusters.iter().take(params.align_windows_per_read_nmax) {
        let (wts, stitch_cluster, stitch_is_reverse, stitch_read) = stitch_seeds_core(
            cluster,
            &combined_read,
            index,
            &scorer,
            junction_db,
            params.align_transcripts_per_window_nmax,
            params.align_mates_gap_max.into(),
            &mut max_score_mate,
            debug_name,
        );
        let mut chim_window: Vec<crate::chimeric::WinTr> = Vec::new();
        let str_ = u8::from(stitch_is_reverse);
        for wt in &wts {
            // A window transcript at score 0 or less (floored, after an end-to-end
            // extension over adapter or into a chromosome edge) is never STAR's `trBest`,
            // which starts at score 0 and needs more (`ReadAlign_stitchPieces.cpp:328`),
            // nor reported; a read with nothing else is "other". It stays in `trAll`,
            // which chimeric detection reads.
            let scored = wt.window_score > 0;
            if !scored && !chim_on {
                continue;
            }
            let split_result =
                split_combined_wt(wt, len1, len2, stitch_is_reverse, scorer.align_intron_min);
            if let Some((m1_wt, m2_wt)) = split_result {
                let (m1_read_slice, m1_orig_rev, m2_read_slice, m2_orig_rev) = if stitch_is_reverse
                {
                    // stitch_read = [mate2(0..len2) | SPACER | RC(mate1)(len2+1..)]
                    (
                        &stitch_read[len2 + 1..], // RC(mate1_seq)
                        true,                     // mate1 5' at right in RC
                        &stitch_read[..len2],     // mate2_seq
                        false,                    // mate2 5' at left
                    )
                } else {
                    // stitch_read = [mate1(0..len1) | SPACER | RC(mate2)(len1+1..)]
                    (
                        &stitch_read[..len1],     // mate1_seq
                        false,                    // mate1 5' at left
                        &stitch_read[len1 + 1..], // RC(mate2_seq)
                        true,                     // mate2 5' at right in RC
                    )
                };

                // Suppress inner-side extensions for each mate.
                // Inner = 3' end: right for forward (orig_is_rev=false), left for reverse.
                let Some(mut t1) = finalize_transcript(
                    &m1_wt,
                    m1_read_slice,
                    index,
                    &scorer,
                    &stitch_cluster,
                    m1_orig_rev,
                    m1_orig_rev,  // no_left_ext = inner for reverse (orig_is_rev=true)
                    !m1_orig_rev, // no_right_ext = inner for forward (orig_is_rev=false)
                ) else {
                    continue;
                };
                let Some(mut t2) = finalize_transcript(
                    &m2_wt,
                    m2_read_slice,
                    index,
                    &scorer,
                    &stitch_cluster,
                    m2_orig_rev,
                    m2_orig_rev,  // no_left_ext = inner for reverse (orig_is_rev=true)
                    !m2_orig_rev, // no_right_ext = inner for forward (orig_is_rev=false)
                ) else {
                    continue;
                };
                // Both halves carry the pair's stitched mismatch count (STAR's trA.nMM,
                // which also bounds each extension); keep it once, on mate1, so that
                // the mates sum to STAR's nMM for the pair.
                t2.n_mismatch -= m2_wt.n_mismatch;

                any_transcript |= scored;
                if stitch_is_reverse {
                    t1.is_reverse = true;
                    t2.is_reverse = false;
                } else {
                    t1.is_reverse = false;
                    t2.is_reverse = true;
                }

                // STAR's genomic-length penalty spans the first exon's start to the LAST
                // exon's end (`stitchWindowAligns.cpp:221-223`). When the mates overlap
                // and the second one ends before the first, that is not the pair's extent.
                let combined_span = match (wt.exons.first(), wt.exons.last()) {
                    (Some(first), Some(last)) => last.genome_end - first.genome_start,
                    _ => t1.genome_end.max(t2.genome_end) - t1.genome_start.min(t2.genome_start),
                };
                let combined_wt_score = wt.score + scorer.genomic_length_penalty(combined_span);
                // trBest keeps STAR's own score and length: the penalty is taken over
                // first exon start to last exon end in transcript order, which differs
                // from the span of the two mates when they overlap or protrude
                // (stitchWindowAligns.cpp, scoreGenomicLength).
                let star_g_length = match (wt.exons.first(), wt.exons.last()) {
                    (Some(f), Some(l)) => l.genome_end.saturating_sub(f.genome_start),
                    _ => combined_span,
                };
                if scored {
                    note_best(
                        wt.score + scorer.genomic_length_penalty(star_g_length),
                        t1.n_mismatch + t2.n_mismatch,
                        star_g_length,
                    );
                }

                let pair = try_pair_transcripts(
                    &t1,
                    &t2,
                    len1,
                    len2,
                    params,
                    combined_score_threshold,
                    combined_wt_score,
                );
                // STAR's `trAll` holds every pair stitching kept. The absolute
                // score floor in `try_pair_transcripts` is an early `mappedFilter`,
                // not a stitching rule, so chimeric detection must still see a
                // pair that only fails that floor — it is often `trBest`.
                if chim_on
                    && (pair.is_some()
                        || try_pair_transcripts(
                            &t1,
                            &t2,
                            len1,
                            len2,
                            params,
                            i32::MIN,
                            combined_wt_score,
                        )
                        .is_some())
                {
                    // The strand frame starts with mate1 forward, mate2
                    // reversed: `[mate1 | spacer | RC(mate2)]` and its reverse
                    // complement.
                    let (first, ff, second, sf, off) = if stitch_is_reverse {
                        (&t2, 1, &t1, 0, len2 + 1)
                    } else {
                        (&t1, 0, &t2, 1, len1 + 1)
                    };
                    chim_window.extend(crate::chimeric::WinTr::pair(
                        first,
                        ff,
                        second,
                        sf,
                        off,
                        str_,
                        wt.window_score,
                        combined_len,
                    ));
                }
                if let Some(pair) = pair.filter(|_| scored) {
                    alignments.push(PairedAlignmentResult::BothMapped(Box::new(pair)));
                }
            } else {
                // Single-mate WT
                let all_m1 = wt.exons.iter().all(|e| e.mate_id == 0);
                let all_m2 = wt.exons.iter().all(|e| e.mate_id == 1);
                if all_m1 {
                    let (read_slice, orig_rev) = if stitch_is_reverse {
                        (&stitch_read[len2 + 1..], true)
                    } else {
                        (&stitch_read[..len1], false)
                    };
                    let m1_wt = crate::align::stitch::rebase_single_mate_wt(
                        wt,
                        crate::align::stitch::mate_read_offset(0, len1, len2, stitch_is_reverse),
                    );
                    if let Some(mut t) = finalize_transcript(
                        &m1_wt,
                        read_slice,
                        index,
                        &scorer,
                        &stitch_cluster,
                        orig_rev,
                        false,
                        false,
                    ) {
                        t.is_reverse = stitch_is_reverse;
                        any_transcript |= scored;
                        if scored {
                            note_best(t.score, t.n_mismatch, t.genome_end - t.genome_start);
                        }
                        if chim_on {
                            chim_window.extend(crate::chimeric::WinTr::single(
                                &t,
                                str_,
                                crate::align::stitch::mate_read_offset(
                                    0,
                                    len1,
                                    len2,
                                    stitch_is_reverse,
                                ),
                                0,
                                combined_len,
                            ));
                        }
                        if scored {
                            alignments.push(PairedAlignmentResult::HalfMapped {
                                mapped_transcript: t,
                                mate1_is_mapped: true,
                            });
                        }
                    }
                } else if all_m2 {
                    let (read_slice, orig_rev) = if stitch_is_reverse {
                        (&stitch_read[..len2], false)
                    } else {
                        (&stitch_read[len1 + 1..], true)
                    };
                    let m2_wt = crate::align::stitch::rebase_single_mate_wt(
                        wt,
                        crate::align::stitch::mate_read_offset(1, len1, len2, stitch_is_reverse),
                    );
                    if let Some(mut t) = finalize_transcript(
                        &m2_wt,
                        read_slice,
                        index,
                        &scorer,
                        &stitch_cluster,
                        orig_rev,
                        false,
                        false,
                    ) {
                        t.is_reverse = !stitch_is_reverse;
                        any_transcript |= scored;
                        if scored {
                            note_best(t.score, t.n_mismatch, t.genome_end - t.genome_start);
                        }
                        if chim_on {
                            chim_window.extend(crate::chimeric::WinTr::single(
                                &t,
                                str_,
                                crate::align::stitch::mate_read_offset(
                                    1,
                                    len1,
                                    len2,
                                    stitch_is_reverse,
                                ),
                                1,
                                combined_len,
                            ));
                        }
                        if scored {
                            alignments.push(PairedAlignmentResult::HalfMapped {
                                mapped_transcript: t,
                                mate1_is_mapped: false,
                            });
                        }
                    }
                }
            }
        }
        if chim_on {
            chim_windows.push(chim_window);
        }
    }

    // STAR's chimericDetection over the combined-read window transcripts. It
    // runs after multMapSelect/mappedFilter whatever their outcome, and reads
    // nothing they decide, so it is done here, before the decision tree
    // consumes the pairs.
    let pe_chimeric = if chim_on {
        let read = crate::chimeric::ChimRead::new(
            &combined_read,
            [len1, len2],
            read_name,
            [mate1_seq, mate2_seq],
        );
        crate::chimeric::chimeric_detection(chim_windows, &read, &index.genome, &scorer, params)
    } else {
        Vec::new()
    };

    // --peOverlapNbasesMin: if the mates overlap in genome space, merge them into one
    // single-end read, align that merged read through the same SE pipeline (`align_read`,
    // this module), and convert each resulting SE transcript back into a two-mate pair,
    // rescoring from scratch in the PE frame (`crate::align::pe_overlap`). STAR's semantics
    // (mirrored here, per `star_pe_overlap.rs` in the sister project STAR-rs) are an
    // unconditional overwrite: if the merge succeeds and at least one transcript converts,
    // the separate-mate `alignments` computed above are replaced outright — no additional
    // score comparison, and the multimap-range filter below is not skipped, it just runs once
    // on the replaced set instead of twice.
    if params.pe_overlap_nbases_min > 0 {
        let m1_slice = &combined_read[..len1];
        let m2rc_slice = &combined_read[len1 + 1..];
        if let Some(merge) = crate::align::pe_overlap::pe_merge_mates(
            m1_slice,
            m2rc_slice,
            params.pe_overlap_nbases_min,
            params.pe_overlap_mmp,
        ) {
            // STAR's peMergeRA->mapOneRead() is a FIND step: it locates windows on the
            // merged read WITHOUT the read-length quality gates (mappedFilter runs later,
            // at the PE level, on the reconstructed pair — ReadAlign_oneRead.cpp:87-91).
            // Applying the SE mappedFilter here (on the longer merged length) would drop
            // valid merges the PE stage would keep. So find on the merged read with the
            // length-relative gates disabled; the PE decision tree below does the real
            // filtering after convert_merged_transcript_to_pe.
            let mut merge_params = params.clone();
            merge_params.out_filter_match_nmin = 0;
            merge_params.out_filter_match_nmin_over_lread = 0.0;
            merge_params.out_filter_score_min_over_lread = 0.0;
            // STAR's copyRead hands the merged read the pair's mismatch cap.
            merge_params.out_filter_mismatch_nmax = scorer.n_mm_max;
            merge_params.out_filter_mismatch_nover_read_lmax = 1.0;
            let (merged_transcripts, _merged_chim, _n_mapq, _unmapped, _best) =
                align_read_inner(&merge.merged, read_name, index, &merge_params, false, None)?;
            // STAR converts the merged read's transcripts window by window
            // (ReadAlign_peOverlapMergeMap.cpp:276-302), so the pairs keep its window
            // order, not the primary-first order align_read_inner returns.
            let mut merged_transcripts = merged_transcripts;
            merged_transcripts.sort_by_key(|t| t.output_rank);
            let mut converted: Vec<PairedAlignmentResult> = Vec::new();
            for t in &merged_transcripts {
                let Some((m1, m2)) = crate::align::pe_overlap::convert_merged_transcript_to_pe(
                    t,
                    &merge,
                    mate1_seq,
                    mate2_seq,
                    &index.genome,
                    &scorer,
                ) else {
                    continue;
                };
                let m1_span = m1.genome_end - m1.genome_start;
                let m2_span = m2.genome_end - m2.genome_start;
                let is_proper_pair = check_proper_pair(&m1, &m2, params);
                let insert_size = calculate_insert_size(&m1, &m2);
                let mut pair = PairedAlignment {
                    output_rank: 0,
                    combined_wt_score: (m1.score - scorer.genomic_length_penalty(m1_span))
                        + (m2.score - scorer.genomic_length_penalty(m2_span)),
                    mate1_transcript: m1,
                    mate2_transcript: m2,
                    mate1_region: (0, len1),
                    mate2_region: (0, len2),
                    is_proper_pair,
                    insert_size,
                    merged_indels: Some(merged_indels(t)),
                };
                // STAR's alignScore takes the length penalty over first exon start to last
                // exon end in transcript order (Transcript_alignScore.cpp:55-58), not the
                // pair's extent: shorter when the mates protrude past each other.
                pair.combined_wt_score += scorer.genomic_length_penalty(pair.star_g_length());
                converted.push(PairedAlignmentResult::BothMapped(Box::new(pair)));
            }
            if !converted.is_empty() {
                pe_overlap_replaced = true;
                alignments = converted;
            }
        }
    }

    // --- Decision tree: dedup, score-filter, quality-filter, too many loci ---

    // Step 1: position dedup — remove exact (chr, mate positions, strands, CIGARs) duplicates.
    // Run dedup BEFORE score-range filter so the backup pool is already deduplicated.
    // (STAR's ordering is multMapSelect → dedup, but dedup before multMapSelect is equivalent
    // since removing exact duplicates doesn't change the best score.)
    // Order-preserving exact dedup (keep first in discovery order). We must not
    // sort by position here: STAR's primary tie-break falls back to the
    // earliest-discovered alignment, so discovery order has to survive to the
    // primary-selection sort below.
    {
        // Keyed on the mate positions, with the CIGARs of one key compared
        // directly: no CIGAR string is built per alignment.
        type MatePos = Option<(usize, u64, bool)>;
        let mut firsts: rustc_hash::FxHashMap<[MatePos; 2], Vec<usize>> =
            rustc_hash::FxHashMap::default();
        let keep: Vec<bool> = alignments
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let mates = a.mates();
                let same = firsts
                    .entry(mates.map(|m| m.map(|t| (t.chr_idx, t.genome_start, t.is_reverse))))
                    .or_default();
                let dup = same.iter().any(|&j| {
                    alignments[j]
                        .mates()
                        .iter()
                        .zip(&mates)
                        .all(|(q, m)| q.map(|t| &t.cigar) == m.map(|t| &t.cigar))
                });
                if !dup {
                    same.push(i);
                }
                !dup
            })
            .collect();
        let mut keep = keep.into_iter();
        alignments.retain(|_| keep.next().unwrap_or(true));
    }

    // Step 2: score-range filter (STAR's multMapSelect).
    if let Some(best_score) = alignments.iter().map(PairedAlignmentResult::score).max() {
        let score_threshold = best_score - params.out_filter_multimap_score_range;
        alignments.retain(|a| a.score() >= score_threshold);
    }

    if params.out_multimapper_order == MultimapperOrder::Random {
        // Under Random, the tied top-score prefix is shuffled with a per-read seed
        // (deterministic per read, so thread-count invariant).
        alignments.sort_by_key(|a| {
            let t = a.mates().into_iter().flatten().next();
            (
                std::cmp::Reverse(a.score()),
                t.map(|t| (t.chr_idx, t.genome_start, t.is_reverse)),
            )
        });
        shuffle_tied_prefix(
            &mut alignments,
            PairedAlignmentResult::score,
            per_read_seed(params.run_rng_seed, read_name),
        );
        for (rank, alignment) in alignments.iter_mut().enumerate() {
            *alignment.output_rank_mut() = rank as u32;
        }
    } else {
        mult_map_order(
            &mut alignments,
            PairedAlignmentResult::score,
            // Converted pairs take as trBest the first window with a strictly higher
            // score, with no gLength tie-break (ReadAlign_peOverlapMergeMap.cpp:296-299).
            |a: &PairedAlignmentResult| if pe_overlap_replaced { 0 } else { a.g_length() },
            PairedAlignmentResult::output_rank_mut,
            params.out_sam_mult_nmax >= 0,
        );
    }

    // `--peOverlapNbasesMin` may have replaced the pairs: fold the final ones into
    // trBest too (the best pair is STAR's trBest whenever a pair exists).
    for a in alignments.iter().filter(|_| pe_overlap_replaced) {
        let score = a.score();
        if best_tr.is_none_or(|(b, _)| score > b.score) {
            let n_mm = a.mates().iter().flatten().map(|t| t.n_mismatch).sum();
            best_tr = Some((BestTr { score, n_mm }, 0));
        }
    }
    let best_tr = best_tr.map_or_else(BestTr::default, |(b, _)| b);

    // Step 4: quality filter (mappedFilter). It looks at the best alignment only,
    // and a failure unmaps the read with that reason.
    if let Some(reason) =
        filter_paired_transcripts(&mut alignments, mate1_seq, mate2_seq, &index.genome, params)
    {
        return Ok((Vec::new(), pe_chimeric, 0, Some(reason), best_tr));
    }

    // Step 5: too-many-loci — STAR checks `multi` AFTER mappedFilter, only when the
    // best alignment passes the score/match/mismatch gates (ReadAlign_mappedFilter.cpp).
    // Alignments that survive quality but exceed outFilterMultimapNmax → too many loci;
    // a read whose best alignment fails quality was already emptied above (→ unmapped).
    let n_loci = alignments.len();
    if n_loci > params.out_filter_multimap_nmax as usize {
        return Ok((
            Vec::new(),
            pe_chimeric,
            n_loci,
            Some(UnmappedReason::TooManyLoci),
            best_tr,
        ));
    }

    if alignments.is_empty() {
        // STAR splits this case in two (`ReadAlign_mappedFilter.cpp`): a read
        // with no good window at all is `unmappedOther` ("other"), and only a
        // read that *had* a window whose best transcript failed the score or
        // length thresholds is `unmappedShort` ("too short"). Reporting every
        // unmapped pair as too short empties the "other" bucket, which is what
        // #48 measured on paired-end data.
        let reason = if clusters.is_empty() || !any_transcript {
            UnmappedReason::Other
        } else {
            UnmappedReason::TooShort
        };
        return Ok((Vec::new(), pe_chimeric, 0, Some(reason), best_tr));
    }

    Ok((alignments, pe_chimeric, n_loci, None, best_tr))
}

/// Attempt to pair two per-mate transcripts into a PairedAlignment.
///
/// Returns `None` if the mates are incompatible (same strand, different chr, too far, etc.).
#[allow(clippy::too_many_arguments)]
fn try_pair_transcripts(
    t1: &Transcript,
    t2: &Transcript,
    len1: usize,
    len2: usize,
    params: &Parameters,
    combined_score_threshold: i32,
    combined_wt_score: i32,
) -> Option<PairedAlignment> {
    // Must be same chromosome
    if t1.chr_idx != t2.chr_idx {
        return None;
    }
    // Must be opposite strands (FR or RF)
    if t1.is_reverse == t2.is_reverse {
        return None;
    }

    // Determine left mate (smaller genome_start) and right mate for distance checks
    let (left, right) = if t1.genome_start <= t2.genome_start {
        (t1, t2)
    } else {
        (t2, t1)
    };

    // Reject degenerate pairs (right ends before left starts → negative insert)
    if right.genome_end <= left.genome_start {
        return None;
    }

    // STAR limits the gap between the mates, not the fragment span: mate B's first
    // base may start at most alignMatesGapMax after mate A's end
    // (stitchAlignToTranscript.cpp:354). With the default 0 there is no limit.
    if params.align_mates_gap_max > 0
        && right.genome_start > left.genome_end + params.align_mates_gap_max as u64
    {
        return None;
    }

    // SCORE-GATE: reject pairs where score is below the absolute floor
    if combined_wt_score + params.out_filter_multimap_score_range < combined_score_threshold {
        return None;
    }

    // Junction consistency in overlap region
    // STAR's order is the stitching frame: mate1 first on the forward strand.
    let (first, second) = if t1.is_reverse { (t2, t1) } else { (t1, t2) };
    if !pe_junctions_consistent(first, second) {
        return None;
    }

    let is_proper_pair = check_proper_pair(t1, t2, params);
    let insert_size = calculate_insert_size(t1, t2);

    Some(PairedAlignment {
        output_rank: 0,
        mate1_transcript: t1.clone(),
        mate2_transcript: t2.clone(),
        mate1_region: (0, len1),
        mate2_region: (0, len2),
        is_proper_pair,
        insert_size,
        combined_wt_score,
        merged_indels: None,
    })
}

/// STAR's indel counts of a merged-read transcript as the converted pair keeps them:
/// `lDel` is set to `nDel` (ReadAlign_peOverlapMergeMap.cpp:255-258).
fn merged_indels(t: &Transcript) -> [u32; 4] {
    use noodles::sam::alignment::record::cigar::op::Kind;
    let ops = |kind| t.cigar.iter().filter(move |op| op.kind() == kind);
    let n_del = ops(Kind::Deletion).count() as u32;
    let ins = ops(Kind::Insertion);
    [
        ins.clone().count() as u32,
        ins.map(|op| op.len() as u32).sum(),
        n_del,
        n_del,
    ]
}

/// Check if paired alignment is a proper pair (SAM flag 0x2).
///
/// STAR's SAM test (ReadAlign_outputTranscriptSAM.cpp:79-81) is geometric: in
/// transcript order (mate 1 first on the forward strand), the first mate may not start
/// before the second, nor end after it, beyond its own soft clip. Stitching rejects
/// such pairs with the default alignEndsProtrude 0, but the pairs converted from a
/// `--peOverlapNbasesMin` merge (`peOverlapSEtoPE`) never pass that gate. The clips are
/// in the clipped read's frame, as STAR's EX_R (`--clip*` bases are added at output).
/// BAM output sets 0x2 on every two-mate alignment (ReadAlign_alignBAM.cpp:189-192).
/// alignMatesGapMax plays no part in it.
pub(crate) fn check_proper_pair(
    mate1_trans: &Transcript,
    mate2_trans: &Transcript,
    params: &Parameters,
) -> bool {
    use noodles::sam::alignment::record::cigar::op::{Kind, Op};
    if params.bam_output() {
        return true;
    }
    let (first, second) = if mate1_trans.is_reverse {
        (mate2_trans, mate1_trans)
    } else {
        (mate1_trans, mate2_trans)
    };
    let clip = |op: Option<&Op>| {
        op.filter(|op| op.kind() == Kind::SoftClip)
            .map_or(0, |op| op.len() as u64)
    };
    first.genome_start <= second.genome_start + clip(first.cigar.first())
        && first.genome_end <= second.genome_end + clip(second.cigar.last())
}

/// Calculate signed insert size (TLEN)
pub(crate) fn calculate_insert_size(mate1_trans: &Transcript, mate2_trans: &Transcript) -> i32 {
    // STAR outSAMtlen=1 (default): tlen is computed from the combined PE transcript span,
    // not from max/min of individual mate endpoints.
    //
    // Forward cluster (mate1 forward, mate2 reverse — FR pair):
    //   tlen = mate2.genome_end - mate1.genome_start
    //   mate1 (imate=0 in combined transcript) gets +tlen
    //
    // Reverse cluster (mate1 reverse, mate2 forward — RF pair):
    //   tlen = mate1.genome_end - mate2.genome_start
    //   mate2 (imate=0 in combined transcript) gets +tlen, so mate1 gets -tlen
    //
    // This correctly handles:
    //   - Same-start overlapping pairs (uses trailing mate's end, not max of both)
    //   - RF pairs at same position (mate2 gets +tlen, not mate1)
    if !mate1_trans.is_reverse {
        // Forward cluster: mate1 on left
        (mate2_trans.genome_end - mate1_trans.genome_start) as i32
    } else {
        // Reverse cluster: mate2 on left, so mate1 gets negative tlen
        -((mate1_trans.genome_end - mate2_trans.genome_start) as i32)
    }
}

/// Filter a pair's alignments by quality thresholds.
/// STAR's mappedFilter applies ALL quality checks to trBest (the highest-scoring transcript).
fn filter_paired_transcripts(
    alignments: &mut Vec<PairedAlignmentResult>,
    mate1_seq: &[u8],
    mate2_seq: &[u8],
    genome: &crate::genome::Genome,
    params: &Parameters,
) -> Option<UnmappedReason> {
    // STAR's mappedFilter (ReadAlign_mappedFilter.cpp) applies ALL quality thresholds to trBest
    // (the highest-scoring transcript), NOT to each individual transcript. If trBest passes,
    // all transcripts in the score window are included (they affect NH/MAPQ). If trBest fails,
    // the read is unmapped.
    //
    // Returns why the read is unmapped when the best alignment fails, in STAR's
    // order: too short (score or matched bases), then too many mismatches.
    // The alignments arrive sorted by score (and shuffled among ties under
    // `--outMultimapperOrder Random`), so the first is the primary, as in SE.
    // `max_by_key` would return the *last* of tied alignments.
    let best = alignments.first()?;
    // The combined read's length, also when only one mate aligned.
    let combined_lread_m1 = (mate1_seq.len() + mate2_seq.len()) as f64;
    let mates = best.mates();
    let combined_score = best.score();

    if combined_score < params.out_filter_score_min
        || combined_score < (params.out_filter_score_min_over_lread * combined_lread_m1) as i32
    {
        alignments.clear();
        return Some(UnmappedReason::TooShort);
    }

    // STAR's `nMatch` (read == genome) and `rLength` (aligned bases) of the
    // combined transcript: the mismatch ratio is over `rLength`, not the
    // read length (`ReadAlign_mappedFilter.cpp`).
    let combined_match = mates[0].map_or(0, |t| star_n_match(t, mate1_seq, genome))
        + mates[1].map_or(0, |t| star_n_match(t, mate2_seq, genome));
    if combined_match < params.out_filter_match_nmin
        || combined_match < (params.out_filter_match_nmin_over_lread * combined_lread_m1) as u32
    {
        alignments.clear();
        return Some(UnmappedReason::TooShort);
    }

    let combined_nm: u32 = mates.iter().flatten().map(|t| t.n_mismatch).sum();
    let combined_r_length: u32 = mates.iter().flatten().map(|t| star_r_length(t)).sum();
    if combined_nm > params.mismatch_nmax_total(mate1_seq.len() + mate2_seq.len())
        || f64::from(combined_nm) / f64::from(combined_r_length.max(1))
            > params.out_filter_mismatch_nover_lmax
    {
        alignments.clear();
        return Some(UnmappedReason::TooManyMismatches);
    }
    // Too many loci is the caller's to decide, after these gates and with the
    // loci count intact; clearing here made it unreachable and turned those
    // reads into "too short" (STAR: unmapType 3 vs 1).
    None
}

/// A transcript's exons as `(genome_start, genome_end)` runs, plus for each gap
/// between consecutive exons whether it is a splice junction (`N`) rather than an
/// indel. STAR's exon list splits at every gap (`canonSJ >= 0` marks junctions).
fn exon_runs_and_gaps(t: &Transcript) -> (Vec<(u64, u64)>, Vec<bool>) {
    use noodles::sam::alignment::record::cigar::op::Kind;
    let mut exons: Vec<(u64, u64)> = Vec::new();
    let mut gaps: Vec<bool> = Vec::new();
    let mut genome_pos = t.genome_start;
    // True when the next aligned base starts a new exon (after a gap op).
    let mut pending_gap: Option<bool> = None;
    for op in &t.cigar {
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                match pending_gap.take() {
                    Some(is_junction) => {
                        gaps.push(is_junction);
                        exons.push((genome_pos, genome_pos));
                    }
                    None if exons.is_empty() => exons.push((genome_pos, genome_pos)),
                    None => {}
                }
                genome_pos += op.len() as u64;
                if let Some(last) = exons.last_mut() {
                    last.1 = genome_pos;
                }
            }
            Kind::Deletion => {
                genome_pos += op.len() as u64;
                pending_gap = Some(pending_gap.unwrap_or(false));
            }
            Kind::Skip => {
                genome_pos += op.len() as u64;
                pending_gap = Some(true);
            }
            Kind::Insertion => {
                pending_gap = Some(pending_gap.unwrap_or(false));
            }
            Kind::SoftClip | Kind::HardClip | Kind::Pad => {}
        }
    }
    (exons, gaps)
}

/// Junction consistency of overlapping mates, STAR's check in
/// `stitchWindowAligns.cpp` ("check for junctions consistency").
///
/// `first` is the mate that comes first in the stitching frame (mate1 on the
/// forward strand, mate2 on the reverse strand), `second` the other. When the
/// last exon of `first` runs past the start of `second`, the junctions of
/// `first` from the first one that lies past the end of `second`'s first exon
/// are compared pairwise, in order, with the junctions of `second`, and must be
/// identical. The walk ends as soon as either mate runs out of junctions, so a
/// junction of `first` that `second` simply reads through (an unspliced mate
/// across the intron) is accepted, as STAR does.
pub(crate) fn pe_junctions_consistent(first: &Transcript, second: &Transcript) -> bool {
    let (e1, g1) = exon_runs_and_gaps(first);
    let (e2, g2) = exon_runs_and_gaps(second);
    let (Some(last1), Some(first2)) = (e1.last(), e2.first()) else {
        return true;
    };
    // Mates do not overlap: nothing to compare.
    if last1.1 <= first2.0 {
        return true;
    }
    // First junction (gap) of `first` whose right exon starts past the end of
    // `second`'s first exon.
    let mut i1 = 1usize;
    while i1 < e1.len() {
        if e1[i1].0 >= first2.1 {
            break;
        }
        i1 += 1;
    }
    let mut i2 = 1usize;
    while i1 < e1.len() && i2 < e2.len() {
        if !g1[i1 - 1] {
            i1 += 1;
            continue;
        }
        if !g2[i2 - 1] {
            i2 += 1;
            continue;
        }
        if e1[i1].0 != e2[i2].0 || e1[i1 - 1].1 != e2[i2 - 1].1 {
            return false;
        }
        i1 += 1;
        i2 += 1;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::score::SpliceMotif;
    use crate::align::transcript::Exon;
    use crate::params::IntronMotifFilter;

    use crate::genome::Genome;
    use crate::index::packed_array::PackedArray;
    use crate::index::sa_index::SaIndex;
    use crate::index::suffix_array::SuffixArray;
    use noodles::sam::alignment::record::cigar;

    fn default_params() -> Parameters {
        // Parse empty args to get default parameters
        Parameters::parse_from(["rustar-aligner", "--readFilesIn", "test.fq"])
    }

    fn make_test_index() -> GenomeIndex {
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

        // Create dummy SA and SAindex (would need real index for actual alignment)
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

    /// Overlapping mates: STAR's `gLength` runs from the first mate's start to
    /// the second mate's end in transcript order, not over the pair's extent,
    /// and it decides which of two equal-scoring pairs is primary. The numbers
    /// are a read of a 45+45 mouse pair where STAR picks the first locus.
    #[test]
    fn pair_g_length_is_stars_transcript_order_span() {
        let tr = |gs: u64, ge: u64, is_reverse: bool| Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: gs,
            genome_end: ge,
            is_reverse,
            exons: vec![Exon {
                genome_start: gs,
                genome_end: ge,
                read_start: 0,
                read_end: (ge - gs) as usize,
                i_frag: 0,
            }],
            cigar: vec![],
            score: 0,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };
        let pair = |m1: Transcript, m2: Transcript| PairedAlignment {
            output_rank: 0,
            mate1_transcript: m1,
            mate2_transcript: m2,
            mate1_region: (0, 45),
            mate2_region: (0, 45),
            is_proper_pair: true,
            merged_indels: None,
            insert_size: 0,
            combined_wt_score: 65,
        };
        // Forward pair, mate 2 protruding left of mate 1: extent 42, STAR 32.
        let a = pair(
            tr(24_147_556, 24_147_586, false),
            tr(24_147_546, 24_147_588, true),
        );
        // Reverse pair, mate 2 first in transcript order: extent 38, STAR 36.
        let b = pair(
            tr(41_027_501, 41_027_535, true),
            tr(41_027_499, 41_027_537, false),
        );
        assert_eq!((a.star_g_length(), b.star_g_length()), (32, 36));

        let mut items = vec![b, a];
        mult_map_order(
            &mut items,
            |p| p.combined_wt_score,
            PairedAlignment::star_g_length,
            |p| &mut p.output_rank,
            false,
        );
        assert_eq!(
            items[0].mate1_transcript.genome_start, 24_147_556,
            "primary"
        );
    }

    #[test]
    fn test_align_read_no_seeds() {
        let index = make_test_index();
        let params = default_params();

        // Read with all N's (no seeds possible)
        let read_seq = vec![4, 4, 4, 4, 4, 4, 4, 4, 4, 4];

        let result = align_read(&read_seq, "READ_001", &index, &params);
        assert!(result.is_ok());

        let (transcripts, chimeras, n_for_mapq, unmapped_reason, _best) = result.unwrap();
        assert_eq!(transcripts.len(), 0); // No alignment
        assert_eq!(chimeras.len(), 0); // No chimeric alignments
        assert_eq!(n_for_mapq, 0);
        assert_eq!(unmapped_reason, Some(UnmappedReason::Other));
    }

    #[test]
    fn test_transcript_filtering_score() {
        let index = make_test_index();
        let mut params = default_params();
        params.out_filter_score_min = 50;

        // Would need actual seeds and alignment to test this properly
        // This test just verifies the function doesn't crash
        let read_seq = vec![0, 1, 2, 3]; // ACGT
        let result = align_read(&read_seq, "READ_002", &index, &params);
        assert!(result.is_ok());
    }

    #[test]
    fn test_transcript_filtering_mismatch() {
        let index = make_test_index();
        let mut params = default_params();
        params.out_filter_mismatch_nmax = 2;

        let read_seq = vec![0, 1, 2, 3]; // ACGT
        let result = align_read(&read_seq, "READ_003", &index, &params);
        assert!(result.is_ok());
    }

    /// A gapless forward or reverse transcript over the test genome.
    fn tx_at(start: u64, len: usize, is_reverse: bool) -> Transcript {
        Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: start,
            genome_end: start + len as u64,
            is_reverse,
            exons: vec![Exon {
                genome_start: start,
                genome_end: start + len as u64,
                read_start: 0,
                read_end: len,
                i_frag: 0,
            }],
            cigar: vec![cigar::Op::new(cigar::op::Kind::Match, len)],
            score: len as i32,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: Vec::new(),
            junction_annotated: Vec::new(),
            junction_strand: vec![],
        }
    }

    /// STAR's `nMatch` counts read == genome only; `rLength` is the aligned
    /// length. They differ by the mismatches and by `N` on either side, which
    /// is what makes `--outFilterMatchNminOverLread` stricter than counting
    /// the `M` operations.
    #[test]
    fn star_n_match_counts_only_bases_that_match() {
        let index = make_test_index(); // genome ACGTACGTNN
        let exact = vec![0, 1, 2, 3, 0, 1, 2, 3];
        let t = tx_at(0, 8, false);
        assert_eq!(star_n_match(&t, &exact, &index.genome), 8);
        assert_eq!(star_r_length(&t), 8);

        let mut one_mm = exact.clone();
        one_mm[2] = 0; // G -> A
        assert_eq!(star_n_match(&t, &one_mm, &index.genome), 7);
        assert_eq!(star_r_length(&t), 8, "rLength still counts the mismatch");

        let mut read_n = exact.clone();
        read_n[5] = 4;
        assert_eq!(star_n_match(&t, &read_n, &index.genome), 7, "read N");

        // The genome's trailing NN: aligned, but neither match nor mismatch.
        let over_n = vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 0];
        assert_eq!(
            star_n_match(&tx_at(0, 10, false), &over_n, &index.genome),
            8
        );
    }

    /// A reverse transcript's CIGAR walks the reverse complement of the read
    /// as sequenced.
    #[test]
    fn star_n_match_reverse_strand_uses_the_reverse_complement() {
        let index = make_test_index();
        let sequenced = vec![0, 1, 2, 3, 0, 1, 2, 3]; // RC of ACGTACGT is ACGTACGT
        assert_eq!(
            star_n_match(&tx_at(0, 8, true), &sequenced, &index.genome),
            8
        );
        let sequenced = vec![3, 3, 3, 3, 3, 3, 3, 3]; // RC is all A: matches A at 0 and 4
        assert_eq!(
            star_n_match(&tx_at(0, 8, true), &sequenced, &index.genome),
            2
        );
    }

    #[test]
    fn intron_filters_follow_star() {
        use crate::align::score::IntronFilter;
        let strand = |m: &SpliceMotif| match m.implied_strand() {
            Some('+') => 1u8,
            Some('-') => 2,
            _ => 0,
        };
        let check = |m: &[SpliceMotif], a: &[bool], f: &IntronFilter| {
            let s: Vec<u8> = m.iter().map(strand).collect();
            f.passes(
                m.iter()
                    .zip(a.iter())
                    .zip(s.iter())
                    .map(|((m, a), s)| (m, a, s)),
            )
        };
        let f = AlignmentScorer::from_params(&default_params()).intron_filter;
        assert!(check(
            &[SpliceMotif::GtAg, SpliceMotif::GcAg],
            &[false, false],
            &f
        ));
        assert!(
            !check(&[SpliceMotif::GtAg, SpliceMotif::CtAc], &[false, false], &f),
            "+ and - junctions in one transcript"
        );
        // Non-canonical junctions carry no strand.
        assert!(check(
            &[SpliceMotif::GtAg, SpliceMotif::NonCanonical],
            &[false, false],
            &f
        ));

        let mut p = default_params();
        p.out_filter_intron_motifs = IntronMotifFilter::RemoveNoncanonicalUnannotated;
        let f = AlignmentScorer::from_params(&p).intron_filter;
        assert!(!check(&[SpliceMotif::NonCanonical], &[false], &f));
        assert!(check(&[SpliceMotif::NonCanonical], &[true], &f));
        p.out_filter_intron_motifs = IntronMotifFilter::RemoveNoncanonical;
        let f = AlignmentScorer::from_params(&p).intron_filter;
        assert!(!check(&[SpliceMotif::NonCanonical], &[true], &f));

        // STAR's sjStr is the annotated strand for an sjdb junction: an
        // annotated non-canonical junction with a defined strand keeps a spliced
        // transcript under intronMotif, and two annotated junctions on opposite
        // strands are inconsistent whatever their motifs.
        let mut p = default_params();
        p.out_sam_strand_field = "intronMotif".into();
        let f = AlignmentScorer::from_params(&p).intron_filter;
        let nc = SpliceMotif::NonCanonical;
        assert!(f.passes([(&nc, &true, &1u8)].into_iter()));
        assert!(!f.passes([(&nc, &true, &0u8)].into_iter()));
        let f = AlignmentScorer::from_params(&default_params()).intron_filter;
        assert!(!f.passes([(&nc, &true, &1u8), (&nc, &true, &2u8)].into_iter()));

        // `--outSAMstrandField intronMotif` also drops a spliced transcript
        // whose strand is undefined (`sjN>0 && sjMotifStrand==0`), but not an
        // unspliced one.
        let mut p = default_params();
        p.out_sam_strand_field = "intronMotif".into();
        let f = AlignmentScorer::from_params(&p).intron_filter;
        assert!(!check(&[SpliceMotif::NonCanonical], &[false], &f));
        assert!(check(
            &[SpliceMotif::NonCanonical, SpliceMotif::GtAg],
            &[false, false],
            &f
        ));
        assert!(check(&[], &[], &f));
    }

    #[test]
    fn test_transcript_multimap_limit() {
        let index = make_test_index();
        let mut params = default_params();
        params.out_filter_multimap_nmax = 5;

        let read_seq = vec![0, 1, 2, 3]; // ACGT
        let result = align_read(&read_seq, "READ_004", &index, &params);
        assert!(result.is_ok());

        let (transcripts, _chimeras, _n_for_mapq, _reason, _best) = result.unwrap();
        assert!(transcripts.len() <= 5);
    }

    #[test]
    fn test_align_paired_read_no_seeds() {
        let index = make_test_index();
        let params = default_params();

        // Both mates with all N's
        let mate1 = vec![4, 4, 4, 4, 4, 4, 4, 4];
        let mate2 = vec![4, 4, 4, 4, 4, 4, 4, 4];

        let result = align_paired_read(&mate1, &mate2, "test", &index, &params);
        assert!(result.is_ok());
        let (paired_alns, _chimeric, n_for_mapq, unmapped_reason, _best) = result.unwrap();
        assert_eq!(paired_alns.len(), 0);
        assert_eq!(n_for_mapq, 0);
        assert!(unmapped_reason.is_some());
    }

    #[test]
    fn test_check_proper_pair_distance() {
        use crate::align::transcript::Exon;
        use cigar::op::{Kind, Op};

        let params = default_params();

        // Create two transcripts on same chromosome
        let t1 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1100,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1100,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let t2 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1200,
            genome_end: 1300,
            is_reverse: true,
            exons: vec![Exon {
                genome_start: 1200,
                genome_end: 1300,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Distance = 300bp, within default limit (auto mode = unlimited)
        assert!(check_proper_pair(&t1, &t2, &params));
    }

    #[test]
    fn test_check_proper_pair_protruding_mates() {
        use cigar::op::{Kind, Op};
        // SRR7155097.100080 under --peOverlapNbasesMin 10: mate 1 reverse 150M at
        // 535971, mate 2 forward 149M1S at 535972. Mate 2 (first in transcript order)
        // starts after mate 1, so STAR's SAM writes 81/161 without 0x2.
        let mate = |start: u64, cigar: Vec<Op>, is_reverse: bool| {
            let len: u64 = cigar
                .iter()
                .filter(|op| op.kind() == Kind::Match)
                .map(|op| op.len() as u64)
                .sum();
            Transcript {
                annot_del: (0, 0),
                output_rank: 0,
                chr_idx: 0,
                genome_start: start,
                genome_end: start + len,
                is_reverse,
                exons: vec![],
                cigar,
                score: 0,
                n_mismatch: 0,
                n_gap: 0,
                n_junction: 0,
                junction_motifs: vec![],
                junction_annotated: vec![],
                junction_strand: vec![],
            }
        };
        let m1 = mate(535_971, vec![Op::new(Kind::Match, 150)], true);
        let m2 = mate(
            535_972,
            vec![Op::new(Kind::Match, 149), Op::new(Kind::SoftClip, 1)],
            false,
        );
        assert!(!check_proper_pair(&m1, &m2, &default_params()));
        // A leading clip on the first mate covers the protruding base.
        let m2_clipped = mate(
            535_972,
            vec![Op::new(Kind::SoftClip, 1), Op::new(Kind::Match, 149)],
            false,
        );
        assert!(check_proper_pair(&m1, &m2_clipped, &default_params()));
        // BAM output sets 0x2 regardless (ReadAlign_alignBAM.cpp:189-192).
        let bam = Parameters::parse_from([
            "rustar-aligner",
            "--readFilesIn",
            "test.fq",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ]);
        assert!(check_proper_pair(&m1, &m2, &bam));
    }

    #[test]
    fn test_mates_gap_max_limits_gap_not_span() {
        use crate::align::transcript::Exon;
        use cigar::op::{Kind, Op};

        let mut params = default_params();
        params.align_mates_gap_max = 300;

        let t1 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1100,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1100,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let t2 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1300,
            genome_end: 1400,
            is_reverse: true,
            exons: vec![Exon {
                genome_start: 1300,
                genome_end: 1400,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Gap 200 (1100..1300), span 400: STAR pairs them under a 300 limit.
        let pair = try_pair_transcripts(&t1, &t2, 100, 100, &params, 0, 200).unwrap();
        assert!(pair.is_proper_pair);
        // A gap above the limit is rejected.
        params.align_mates_gap_max = 199;
        assert!(try_pair_transcripts(&t1, &t2, 100, 100, &params, 0, 200).is_none());
    }

    #[test]
    fn test_calculate_insert_size_positive() {
        use crate::align::transcript::Exon;
        use cigar::op::{Kind, Op};

        // Mate1 is leftmost
        let t1 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1100,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1100,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let t2 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1200,
            genome_end: 1300,
            is_reverse: true,
            exons: vec![Exon {
                genome_start: 1200,
                genome_end: 1300,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let tlen = calculate_insert_size(&t1, &t2);
        assert_eq!(tlen, 300); // Positive because mate1 is leftmost
    }

    #[test]
    fn test_strand_consistency_filter() {
        use crate::align::transcript::{Exon, Transcript};
        use crate::params::IntronStrandFilter;
        use cigar::op::{Kind, Op};

        // Create a transcript with conflicting strand motifs (mixed + and - within one transcript)
        let t_inconsistent = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1300,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1300,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 2,
            junction_motifs: vec![SpliceMotif::GtAg, SpliceMotif::CtAc], // +strand and -strand
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Create a transcript with consistent strand motifs (all + strand)
        let t_consistent = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1300,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1300,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 2,
            junction_motifs: vec![SpliceMotif::GtAg, SpliceMotif::GcAg], // both + strand
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Note: STAR's RemoveInconsistentStrands filters transcripts where
        // junctions have MIXED implied strand (both + and - within one transcript).
        // It does NOT compare junction strand vs alignment strand — a reverse-strand
        // read at a GT/AG junction (antisense of + strand gene) is valid and kept.

        // Verify mixed-strand is detected
        let mut has_plus = false;
        let mut has_minus = false;
        for motif in &t_inconsistent.junction_motifs {
            match motif.implied_strand() {
                Some('+') => has_plus = true,
                Some('-') => has_minus = true,
                _ => {}
            }
        }
        assert!(has_plus && has_minus); // Inconsistent (mixed strands)

        // Verify consistent transcript has no conflict
        has_plus = false;
        has_minus = false;
        for motif in &t_consistent.junction_motifs {
            match motif.implied_strand() {
                Some('+') => has_plus = true,
                Some('-') => has_minus = true,
                _ => {}
            }
        }
        assert!(has_plus && !has_minus); // Consistent (all +)

        // Also verify: single CT/AC on forward-strand or single GT/AG on reverse-strand
        // are NOT filtered (STAR keeps these — antisense reads are valid)
        let ctac_only = vec![SpliceMotif::CtAc];
        let (mut hp, mut hm) = (false, false);
        for m in &ctac_only {
            match m.implied_strand() {
                Some('+') => hp = true,
                Some('-') => hm = true,
                _ => {}
            }
        }
        assert!(!hp && hm); // Only minus → NOT mixed → NOT filtered

        // Verify the filter enum
        assert_ne!(
            IntronStrandFilter::None,
            IntronStrandFilter::RemoveInconsistentStrands
        );
    }

    #[test]
    fn test_calculate_insert_size_negative() {
        use crate::align::transcript::Exon;
        use cigar::op::{Kind, Op};

        // RF pair: mate1 reverse (right side), mate2 forward (left side).
        // STAR reverse cluster: tlen = mate1.genome_end - mate2.genome_start = 1300 - 1000 = 300.
        // mate1 gets -tlen (negative) because mate2 (imate=0 in reverse cluster) is the left mate.
        let t1 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1200,
            genome_end: 1300,
            is_reverse: true, // mate1 is reverse strand → reverse cluster
            exons: vec![Exon {
                genome_start: 1200,
                genome_end: 1300,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let t2 = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1100,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1100,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let tlen = calculate_insert_size(&t1, &t2);
        assert_eq!(tlen, -300); // Negative for mate1 in RF pair (mate2 is the left mate)
    }

    #[test]
    fn test_noncanonical_unannotated_filter() {
        use crate::align::score::SpliceMotif;
        use crate::align::transcript::{Exon, Transcript};
        use cigar::op::{Kind, Op};

        // Helper: check if a transcript would be filtered by RemoveNoncanonicalUnannotated
        // (mirrors the logic in the retain closure)
        let would_filter = |t: &Transcript| -> bool {
            t.junction_motifs
                .iter()
                .zip(t.junction_annotated.iter())
                .any(|(m, annotated)| *m == SpliceMotif::NonCanonical && !annotated)
        };

        let base_transcript = || Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1200,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1200,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 1,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Case 1: NonCanonical + unannotated → should be filtered
        let mut t1 = base_transcript();
        t1.junction_motifs = vec![SpliceMotif::NonCanonical];
        t1.junction_annotated = vec![false];
        assert!(
            would_filter(&t1),
            "NonCanonical + unannotated should be filtered"
        );

        // Case 2: NonCanonical + annotated → should be KEPT
        let mut t2 = base_transcript();
        t2.junction_motifs = vec![SpliceMotif::NonCanonical];
        t2.junction_annotated = vec![true];
        assert!(
            !would_filter(&t2),
            "NonCanonical + annotated should be kept"
        );

        // Case 3: Canonical + unannotated → should be KEPT
        let mut t3 = base_transcript();
        t3.junction_motifs = vec![SpliceMotif::GtAg];
        t3.junction_annotated = vec![false];
        assert!(!would_filter(&t3), "Canonical + unannotated should be kept");

        // Case 4: Mixed — one canonical + one non-canonical unannotated → filtered
        let mut t4 = base_transcript();
        t4.junction_motifs = vec![SpliceMotif::GtAg, SpliceMotif::NonCanonical];
        t4.junction_annotated = vec![true, false];
        assert!(
            would_filter(&t4),
            "Mixed with unannotated non-canonical should be filtered"
        );

        // Case 5: Mixed — one canonical + one non-canonical annotated → kept
        let mut t5 = base_transcript();
        t5.junction_motifs = vec![SpliceMotif::GtAg, SpliceMotif::NonCanonical];
        t5.junction_annotated = vec![false, true];
        assert!(
            !would_filter(&t5),
            "Mixed with annotated non-canonical should be kept"
        );
    }

    #[test]
    fn test_align_paired_both_unmapped() {
        // Both mates are all N's → both unmapped → empty Vec
        let index = make_test_index();
        let params = default_params();

        let mate1 = vec![4, 4, 4, 4, 4, 4, 4, 4];
        let mate2 = vec![4, 4, 4, 4, 4, 4, 4, 4];

        let (results, _chimeric, n_for_mapq, unmapped_reason, _best) =
            align_paired_read(&mate1, &mate2, "test", &index, &params).unwrap();
        assert!(results.is_empty(), "Both unmapped should return empty Vec");
        assert_eq!(n_for_mapq, 0);
        assert!(unmapped_reason.is_some(), "Should have unmapped reason");
    }

    #[test]
    fn test_paired_alignment_result_enum_variants() {
        use crate::align::transcript::Exon;
        use cigar::op::{Kind, Op};

        let transcript = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 1000,
            genome_end: 1100,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 1000,
                genome_end: 1100,
                read_start: 0,
                read_end: 100,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 100)],
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        // Test BothMapped variant
        let both = PairedAlignmentResult::BothMapped(Box::new(PairedAlignment {
            output_rank: 0,
            mate1_transcript: transcript.clone(),
            mate2_transcript: transcript.clone(),
            mate1_region: (0, 100),
            mate2_region: (0, 100),
            is_proper_pair: true,
            merged_indels: None,
            insert_size: 200,
            combined_wt_score: 0,
        }));
        assert!(matches!(both, PairedAlignmentResult::BothMapped(_)));

        // Test HalfMapped variant
        let half = PairedAlignmentResult::HalfMapped {
            mapped_transcript: transcript,
            mate1_is_mapped: true,
        };
        assert!(matches!(half, PairedAlignmentResult::HalfMapped { .. }));

        // Verify mate1_is_mapped
        if let PairedAlignmentResult::HalfMapped {
            mate1_is_mapped, ..
        } = half
        {
            assert!(mate1_is_mapped);
        }
    }

    #[test]
    fn mult_map_order_keeps_window_order_and_picks_tr_best() {
        // (score, gLength, output_rank): windows in order A, B, C, D.
        let mut items = vec![(89, 91, 0u32), (89, 90, 0), (88, 91, 0), (89, 90, 0)];
        mult_map_order(&mut items, |t| t.0, |t| t.1, |t| &mut t.2, false);
        // trBest is the first best score with the shortest span (window B).
        assert_eq!(items[0], (89, 90, 1));
        // Output order stays the window order.
        let mut out = items.clone();
        out.sort_by_key(|t| t.2);
        assert_eq!(
            out,
            vec![(89, 91, 0), (89, 90, 1), (88, 91, 2), (89, 90, 3)]
        );
    }

    #[test]
    fn mult_map_order_without_g_length_picks_first_best() {
        // Converted peOverlap pairs: trBest is the first best-scoring window
        // (ReadAlign_peOverlapMergeMap.cpp:296-299), whatever the spans.
        let mut items = vec![(88, 90, 0u32), (89, 91, 0), (89, 90, 0)];
        mult_map_order(&mut items, |t| t.0, |_| 0, |t| &mut t.2, false);
        assert_eq!(items[0], (89, 91, 1));
    }

    #[test]
    fn mult_map_order_with_mult_nmax_swaps_best_to_top() {
        let mut items = vec![(88, 91, 0u32), (89, 91, 0), (87, 91, 0), (89, 90, 0)];
        mult_map_order(&mut items, |t| t.0, |t| t.1, |t| &mut t.2, true);
        // Best-scoring alignments swapped to the top in window order; the first is primary.
        // (STAR swaps in place: [88, 89a, 87, 89b] -> [89a, 88, 87, 89b] -> [89a, 89b, 87, 88].)
        assert_eq!(
            items,
            vec![(89, 91, 0), (89, 90, 1), (87, 91, 2), (88, 91, 3)]
        );
    }

    #[test]
    fn shuffle_tied_prefix_is_deterministic() {
        // Same seed + same input → same permutation on reruns.
        let items: Vec<(i32, u32)> = (0..8).map(|i| (100, i)).collect();
        let mut a = items.clone();
        let mut b = items.clone();
        shuffle_tied_prefix(&mut a, |t| t.0, 12345);
        shuffle_tied_prefix(&mut b, |t| t.0, 12345);
        assert_eq!(a, b);
    }

    #[test]
    fn shuffle_tied_prefix_respects_ties() {
        // Only the top-score prefix gets shuffled; lower-scored tail is left alone.
        let mut items = vec![(100, 0u32), (100, 1), (100, 2), (50, 3), (40, 4)];
        shuffle_tied_prefix(&mut items, |t| t.0, 777);
        // Last two elements (non-tied) stay in place.
        assert_eq!(items[3], (50, 3));
        assert_eq!(items[4], (40, 4));
        // Tied prefix contains the original three items in some order.
        let mut top: Vec<u32> = items[..3].iter().map(|t| t.1).collect();
        top.sort_unstable();
        assert_eq!(top, vec![0, 1, 2]);
    }

    #[test]
    fn shuffle_tied_prefix_different_seeds_can_diverge() {
        // Probabilistic: for a tied set of 8, at least two seeds should disagree
        // on the chosen primary. (Exhaustive over a small seed range is fine.)
        let base: Vec<(i32, u32)> = (0..8).map(|i| (100, i)).collect();
        let mut firsts = std::collections::HashSet::new();
        for seed in 0..32u64 {
            let mut v = base.clone();
            shuffle_tied_prefix(&mut v, |t| t.0, seed);
            firsts.insert(v[0].1);
        }
        assert!(
            firsts.len() >= 2,
            "expected different seeds to pick different primaries, got {firsts:?}"
        );
    }

    #[test]
    fn shuffle_tied_prefix_noop_when_no_ties() {
        let mut items = vec![(100, 0u32), (90, 1), (80, 2)];
        let before = items.clone();
        shuffle_tied_prefix(&mut items, |t| t.0, 42);
        assert_eq!(items, before);
    }
    fn cigar_transcript(
        start: u64,
        ops: &[(cigar::op::Kind, usize)],
        is_reverse: bool,
    ) -> Transcript {
        use cigar::op::{Kind, Op};
        let cigar: Vec<Op> = ops.iter().map(|&(k, l)| Op::new(k, l)).collect();
        let ref_len: u64 = ops
            .iter()
            .filter(|(k, _)| matches!(k, Kind::Match | Kind::Deletion | Kind::Skip))
            .map(|&(_, l)| l as u64)
            .sum();
        Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: start,
            genome_end: start + ref_len,
            is_reverse,
            exons: vec![],
            cigar,
            score: 100,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        }
    }

    #[test]
    fn pe_junction_consistency_follows_star_walk() {
        use cigar::op::Kind::{Match, Skip, SoftClip};
        // Mate A splices (100M 200N 50M); mate B reads straight through the
        // intron (150M). STAR's walk ends when B has no junction left, so the
        // pair is accepted (stitchWindowAligns.cpp, "check for junctions
        // consistency").
        let spliced = cigar_transcript(1000, &[(Match, 100), (Skip, 200), (Match, 50)], false);
        let through = cigar_transcript(1040, &[(Match, 150), (SoftClip, 10)], true);
        assert!(pe_junctions_consistent(&spliced, &through));

        // Same junction in both mates: consistent.
        let spliced_b = cigar_transcript(1040, &[(Match, 60), (Skip, 200), (Match, 50)], true);
        assert!(pe_junctions_consistent(&spliced, &spliced_b));

        // Different junction in the overlap: inconsistent.
        let other = cigar_transcript(1040, &[(Match, 60), (Skip, 210), (Match, 50)], true);
        assert!(!pe_junctions_consistent(&spliced, &other));

        // Mates that do not overlap are never compared.
        let far = cigar_transcript(2000, &[(Match, 60), (Skip, 210), (Match, 50)], true);
        assert!(pe_junctions_consistent(&spliced, &far));
    }
}
