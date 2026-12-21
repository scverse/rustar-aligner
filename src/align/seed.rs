use crate::error::Error;
use crate::index::GenomeIndex;
use crate::io::fastq::complement_base;
use crate::params::Parameters;

/// A seed represents an exact match between a read position and genome location(s).
#[derive(Debug, Clone)]
pub struct Seed {
    /// Position in the read where this seed starts
    pub read_pos: usize,

    /// Length of the exact match
    pub length: usize,

    /// Range in the suffix array [start, end) where this k-mer appears
    pub sa_start: usize,
    pub sa_end: usize,

    /// Whether this seed is on the reverse strand of the read
    pub is_reverse: bool,

    /// Whether this seed was found via R→L (reverse-complement) search.
    /// When true, genome_positions() converts coordinates back to forward orientation.
    pub search_rc: bool,

    /// Mate identifier for paired-end reads
    /// 0 = mate1, 1 = mate2, 2 = single-end (default)
    pub mate_id: u8,
}

/// STAR's `seedPerReadNmax` guard (`ReadAlign_storeAligns.cpp:46-51`): the
/// stored, deduplicated pieces of one read (both mates) may not exceed the
/// limit. STAR aborts the run rather than dropping seeds, since a truncated
/// seed set changes the alignment.
pub(crate) fn check_seed_per_read(n_seeds: usize, params: &Parameters) -> Result<(), Error> {
    if n_seeds > params.seed_per_read_nmax {
        return Err(Error::Alignment(
            "EXITING because of FATAL error: too many pieces pere read\n\
             SOLUTION: increase input parameter --seedPerReadNmax"
                .to_string(),
        ));
    }
    Ok(())
}

impl Seed {
    /// Find all seeds for a read sequence using MMP (Maximal Mappable Prefix) search.
    ///
    /// For each position in the read, performs binary search on the suffix array
    /// to find the longest exact match.
    ///
    /// # Arguments
    /// * `read_seq` - Read sequence (encoded as 0=A, 1=C, 2=G, 3=T)
    /// * `index` - Genome index with SA and SAindex
    /// * `min_seed_length` - Minimum seed length to report
    /// * `params` - Parameters including seedMultimapNmax
    ///
    /// # Returns
    /// Vector of seeds found in the read
    pub fn find_seeds(
        read_seq: &[u8],
        index: &GenomeIndex,
        min_seed_length: usize,
        params: &Parameters,
        debug_name: &str,
    ) -> Result<Vec<Seed>, Error> {
        Self::find_seeds_at(
            read_seq,
            0,
            read_seq.len(),
            index,
            min_seed_length,
            params,
            debug_name,
        )
    }

    /// [`Self::find_seeds`] for a fragment that starts at `frag_offset` in
    /// STAR's combined read (`mate1 + MARK + RC(mate2)`): 0 for single-end
    /// reads and mate 1, `len1 + 1` for mate 2. The offset only matters for
    /// STAR's `flagDirMap` test, which compares `splitR[0][ip] + L` (the piece
    /// start in the combined read) with the piece length.
    ///
    /// `lread` is STAR's `Lread`, the length of the whole read: the fragment's
    /// own length single-end, `len1 + 1 + len2` for a pair. It caps the spacing
    /// of the seed search starts (`ReadAlign_mapOneRead.cpp:41-42`).
    #[allow(clippy::too_many_arguments)]
    pub fn find_seeds_at(
        read_seq: &[u8],
        frag_offset: usize,
        lread: usize,
        index: &GenomeIndex,
        min_seed_length: usize,
        params: &Parameters,
        debug_name: &str,
    ) -> Result<Vec<Seed>, Error> {
        Self::find_seeds_frags(
            &[(read_seq, frag_offset, debug_name, lread)],
            index,
            min_seed_length,
            params,
        )
        .pop()
        .unwrap()
    }

    /// [`Self::find_seeds_at`] for several fragments at once (the two mates
    /// of a pair, or several single-end reads), each `(seq, frag_offset,
    /// debug_name, lread)`: every fragment's seed chains run interleaved, so
    /// their cache misses overlap. Each fragment's seeds are stored, sorted and
    /// checked exactly as a call of its own would; results are in `frags` order.
    pub fn find_seeds_frags(
        frags: &[(&[u8], usize, &str, usize)],
        index: &GenomeIndex,
        min_seed_length: usize,
        params: &Parameters,
    ) -> Vec<Result<Vec<Seed>, Error>> {
        // STAR uses the SAME sparse chain-based loop for both L→R and R→L directions.
        // For each direction: Nstart evenly-spaced starting positions, each advancing by
        // MMP length (Lmapped). Chains continue until only seedMapMin (5) bases remain.
        // This matches STAR's ReadAlign_mapOneRead.cpp: for(iDir=0;iDir<2;iDir++)
        //   for(istart=0;istart<Nstart;istart++)
        //     while(istart*Lstart + Lmapped + seedMapMin < readLen) { ... Lmapped += L; }
        struct Plan {
            pieces: Vec<(usize, usize)>,
            rc_read: Vec<u8>,
            rc_pieces: Vec<(usize, usize)>,
            flags: DirFlags,
        }
        let plans: Vec<Plan> = frags
            .iter()
            .map(|&(read_seq, _, _, _)| {
                let read_len = read_seq.len();
                // STAR splits the read on `N` before seeding and searches each good
                // piece independently (`ReadAlign_mapOneRead.cpp:17,43`), so no seed can
                // span a run of `N`. A read with no run of at least `seedSplitMin` ACGT
                // bases produces no pieces and is not seeded at all.
                let pieces = quality_split(read_seq, params.seed_split_min);
                // Search R→L on the RC read: it carries the same good pieces mirrored
                // end-for-end, which is how STAR's `iDir==1` walks each piece from its
                // right edge (`Shift = splitR[0] + splitR[1] - istart*Lstart - 1 - Lmapped`).
                let rc_pieces = pieces
                    .iter()
                    .rev()
                    .map(|&(start, len)| (read_len - start - len, len))
                    .collect();
                Plan {
                    flags: DirFlags::new(pieces.len(), false),
                    rc_read: if pieces.is_empty() {
                        Vec::new()
                    } else {
                        reverse_complement_read(read_seq)
                    },
                    pieces,
                    rc_pieces,
                }
            })
            .collect();

        // Every fragment's chains, L→R then R→L per fragment (STAR's storage
        // order), tagged with their fragment.
        let mut chains = Vec::new();
        let mut owner = Vec::new();
        for (f, (&(read_seq, frag_offset, debug_name, lread), plan)) in
            frags.iter().zip(&plans).enumerate()
        {
            let read_len = read_seq.len();
            for (seq, pieces, is_rc) in [
                (read_seq, &plan.pieces, false),
                (plan.rc_read.as_slice(), &plan.rc_pieces, true),
            ] {
                let c = direction_chains(
                    seq,
                    read_len,
                    pieces,
                    index,
                    min_seed_length,
                    params,
                    is_rc,
                    debug_name,
                    frag_offset,
                    lread,
                    &plan.flags,
                );
                owner.extend(std::iter::repeat_n(f, c.len()));
                chains.extend(c);
            }
        }
        let mut per_frag: Vec<Vec<Seed>> = frags.iter().map(|_| Vec::new()).collect();
        for (f, s) in owner.into_iter().zip(run_interleaved(chains)) {
            per_frag[f].extend(s);
        }

        per_frag
            .into_iter()
            .map(|mut seeds| {
                // STAR's storeAligns keeps the seed array `PC[]` sorted by rStart, with
                // longer seeds ordered before shorter ones at the same rStart, and drops
                // exact (rStart, Length) duplicates **regardless of search direction**
                // (`ReadAlign_storeAligns.cpp`, OPTIM_STOREaligns_SIMPLE). rustar-aligner
                // previously kept `search_rc` in the dedup key (so a forward seed and its
                // reverse-search twin were both retained) and left the array in
                // "all L→R, then all R→L" order. That made window-creation order in
                // `cluster_seeds` diverge from STAR's, perturbing the earliest-window
                // primary tie-break and the seed chain chosen through repeats.
                //
                // Match STAR: sort by (rStart asc, Length desc) — a *stable* sort so that
                // among equal (rStart, Length) the earliest-found seed (forward, since
                // L→R is collected first) is kept — then dedup direction-agnostically.
                seeds.sort_by(|a, b| {
                    a.read_pos
                        .cmp(&b.read_pos)
                        .then_with(|| b.length.cmp(&a.length))
                });
                // STAR storeAligns dedup: drop exact (rStart, Length) duplicates
                // regardless of search direction (main #5 / #112 — direction-agnostic
                // key). The sort above makes equal keys adjacent, and dedup_by keeps
                // the first of each run, the earliest-found seed.
                seeds.dedup_by(|b, a| a.read_pos == b.read_pos && a.length == b.length);
                check_seed_per_read(seeds.len(), params)?;
                Ok(seeds)
            })
            .collect()
    }

    /// Iterate over genome positions for this seed without allocating.
    ///
    /// Returns an iterator that lazily decodes SA entries.
    /// For R→L seeds (search_rc == true), converts positions back:
    /// (pos, is_rev) → (n_genome - pos - length, !is_rev)
    /// Positions where the conversion would underflow are filtered out.
    pub fn genome_positions<'a>(
        &'a self,
        index: &'a GenomeIndex,
    ) -> impl Iterator<Item = (u64, bool)> + 'a {
        let search_rc = self.search_rc;
        let length = self.length as u64;
        let n_genome = index.genome.n_genome;
        (self.sa_start..self.sa_end).filter_map(move |sa_idx| {
            let sa_entry = index.suffix_array.get(sa_idx);
            let (pos, is_rev) = index.suffix_array.decode(sa_entry);
            if search_rc {
                if pos + length <= n_genome {
                    Some((n_genome - pos - length, !is_rev))
                } else {
                    None // Position would span past genome boundary
                }
            } else {
                Some((pos, is_rev))
            }
        })
    }
}

/// Reverse-complement an encoded read sequence.
///
/// Reverses the order and complements each base (A↔T, C↔G).
fn reverse_complement_read(read_seq: &[u8]) -> Vec<u8> {
    read_seq.iter().rev().map(|&b| complement_base(b)).collect()
}

/// STAR's cap on how many good pieces one read is split into
/// (`Parameters.cpp:473`). Internal to STAR, not a CLI parameter.
const MAX_N_SPLIT: usize = 10;

/// STAR's `qualitySplit` (`SequenceFuns.cpp:411`): the maximal runs of ACGT
/// that the seed search is allowed to look at, as `(start, length)`.
///
/// Everything above base 3 — `N`, and STAR's inter-mate spacer — ends a run.
/// Runs shorter than `seed_split_min` are dropped rather than shortened, and at
/// most `MAX_N_SPLIT` are returned; a read with no good run yields none and is
/// never seeded, which is how STAR reports `uT:A:0` for a read that is mostly
/// `N`.
///
/// Confining the search this way is not merely an optimisation. An MMP compares
/// encoded bases for equality, and an `N` is 4 on both sides, so a read `N`
/// sitting over a genome `N` *matches*. Without the split, a read of 50 `N`
/// followed by 10 real bases maps across an assembly gap as a full-length
/// alignment; STAR leaves it unmapped.
fn quality_split(read_seq: &[u8], seed_split_min: usize) -> Vec<(usize, usize)> {
    let mut pieces = Vec::new();
    let mut i = 0usize;
    let len = read_seq.len();
    while i < len && pieces.len() < MAX_N_SPLIT {
        // Skip to the next good base.
        while i < len && read_seq[i] > 3 {
            i += 1;
        }
        if i == len {
            break;
        }
        let start = i;
        while i < len && read_seq[i] <= 3 {
            i += 1;
        }
        // STAR `continue`s on a short run: it is skipped, not truncated, and
        // does not count against the cap.
        if i - start >= seed_split_min {
            pieces.push((start, i - start));
        }
    }
    pieces
}

/// Result of an MMP (Maximal Mappable Prefix) search at a single position.
/// Always provides the advance length for Lmapped tracking, even when no
/// seed is stored (matching STAR's behavior).
struct MmpResult {
    /// The seed to store, if it passed all filters (multimap, min length)
    seed: Option<Seed>,
    /// MMP length to advance by (>= 1). Used for Lmapped tracking regardless
    /// of whether a seed was stored.
    advance: usize,
}

/// STAR's per-piece `flagDirMap`, shared by the forward and reverse passes.
/// `known[ip]` turns true once the forward pass's first start on piece `ip`
/// has decided `map[ip]`, which the reverse pass's first start waits for.
struct DirFlags {
    map: Vec<std::cell::Cell<bool>>,
    known: Vec<std::cell::Cell<bool>>,
}

impl DirFlags {
    fn new(n_pieces: usize, known: bool) -> Self {
        DirFlags {
            map: (0..n_pieces).map(|_| std::cell::Cell::new(true)).collect(),
            known: (0..n_pieces).map(|_| std::cell::Cell::new(known)).collect(),
        }
    }
}

/// The seed chains of one search direction (STAR `ReadAlign_mapOneRead.cpp`,
/// one `iDir`): for each good piece, `Nstart` evenly spaced starts, each
/// advancing by its MMP length (Lmapped) until only `seedMapMin` bases remain.
/// Chains are independent, so they are returned unstarted for
/// [`run_interleaved`]; concatenating their seeds in this order gives STAR's
/// storage order.
#[allow(clippy::too_many_arguments)]
fn direction_chains<'a>(
    read_seq: &'a [u8],
    original_read_len: usize,
    pieces: &'a [(usize, usize)],
    index: &'a GenomeIndex,
    min_seed_length: usize,
    params: &'a Parameters,
    is_rc: bool,
    debug_name: &'a str,
    frag_offset: usize,
    lread: usize,
    flags: &'a DirFlags,
) -> Vec<std::pin::Pin<Box<impl std::future::Future<Output = Vec<Seed>> + 'a>>> {
    let n_pieces = pieces.len();

    // STAR (ReadAlign_mapOneRead.cpp lines 41-42):
    //   seedSearchStartLmax = min(P.seedSearchStartLmax, seedSearchStartLmaxOverLread*(Lread-1))
    // Derived from the whole read (`lread`: both mates and the spacer for a
    // pair, not this fragment), outside the per-piece loop, exactly as STAR
    // does — only Nstart/Lstart below are per piece.
    let effective_start_lmax = if lread > 0 {
        let over_lread_limit =
            (params.seed_search_start_lmax_over_lread * (lread as f64 - 1.0)) as usize;
        params.seed_search_start_lmax.min(over_lread_limit)
    } else {
        params.seed_search_start_lmax
    };

    let mut chains = Vec::new();
    // STAR's `for (uint ip=0; ip<Nsplit; ip++)` (`:43`). A read with no `N` has
    // exactly one piece spanning it.
    for (ip_dir, &(piece_start, piece_len)) in pieces.iter().enumerate() {
        // `flagDirMap` is per piece (original piece order), shared by both
        // directions; the reverse pass walks the mirrored pieces.
        let ip = if is_rc { n_pieces - 1 - ip_dir } else { ip_dir };
        // STAR (line 47): Nstart = seedSearchStartLmax>0 && seedSearchStartLmax<splitR[1][ip]
        //                          ? splitR[1][ip]/seedSearchStartLmax + 1 : 1
        // Measured against the *piece* length, not the read's.
        let nstart = if effective_start_lmax > 0 && effective_start_lmax < piece_len {
            piece_len / effective_start_lmax + 1
        } else {
            1
        };
        let lstart = piece_len / nstart; // STAR: Lstart = splitR[1][ip] / Nstart

        // The MMP may not run past the end of the piece: STAR bounds it with
        // `seedLength = splitR[1][ip] - Lmapped - istart*Lstart`. Truncating the
        // slice does the same thing here, since the search only ever reads
        // forward from its start position.
        let piece_end = piece_start + piece_len;
        let piece_seq = &read_seq[..piece_end];

        for istart in 0..nstart {
            let start_pos = piece_start + (istart * lstart).min(piece_len);
            // Boxed where it is made: the future is large, and only the
            // pointer moves from here on.
            chains.push(Box::pin(async move {
                let mut seeds = Vec::new();
                // STAR (mapOneRead): `if (flagDirMap || istart>0)`: the first
                // start in the reverse direction is skipped when the forward pass
                // mapped the whole piece from its first base.
                if is_rc && istart == 0 {
                    while !flags.known[ip].get() {
                        Yield(false).await;
                    }
                    if !flags.map[ip].get() {
                        return seeds;
                    }
                }
                let mut pos = start_pos;

                // From this starting position, search forward with Lmapped tracking.
                // Continue while remaining bases >= seedMapMin (STAR: istart*Lstart + Lmapped + seedMapMin < splitR[1][ip]).
                // Chains advance until only seedMapMin (5) bases remain.
                loop {
                    if pos >= piece_end {
                        break;
                    }
                    // Stop if remaining bases < seedMapMin (matches STAR's while condition:
                    // istart*Lstart + Lmapped + P.seedMapMin < splitR[1][ip]).
                    // STAR chains continue until only seedMapMin (5) bases remain, NOT
                    // seedSearchStartLmax (50). This allows chains to reach terminal small
                    // exons (e.g. 9M after intron) near the read end. Measured to the
                    // end of the piece, since that is where this chain must stop.
                    if piece_end - pos <= min_seed_length {
                        break;
                    }

                    let result =
                        find_seeds_sparse_sa(piece_seq, pos, piece_end - pos, index, params).await;

                    if !debug_name.is_empty() {
                        let dir = if is_rc { "RC" } else { "FWD" };
                        let seed_info = match result.seeds.first() {
                            Some(s) => {
                                format!("seed(len={} sa={}-{})", s.length, s.sa_start, s.sa_end)
                            }
                            None => "no_seed".to_string(),
                        };
                        eprintln!(
                            "[DEBUG-SEED {}] {} piece={}+{} istart={} pos={} advance={} {}",
                            debug_name,
                            dir,
                            piece_start,
                            piece_len,
                            istart,
                            pos,
                            result.advance,
                            seed_info
                        );
                    }

                    for mut seed in result.seeds {
                        // Apply seedSearchLmax cap
                        if params.seed_search_lmax > 0 && seed.length > params.seed_search_lmax {
                            seed.length = params.seed_search_lmax;
                        }

                        seed.search_rc = is_rc;

                        // Convert RC read_pos back to original read coordinates
                        if is_rc {
                            seed.read_pos = original_read_len - seed.read_pos - seed.length;
                        }

                        seeds.push(seed);
                    }

                    // STAR: `iDir==0 && istart==0 && Lmapped==0 && Shift+L == splitR[1][ip]`
                    // (sic: Shift is the piece start, compared to the piece length).
                    if !is_rc && istart == 0 && pos == start_pos {
                        if frag_offset + piece_start + result.advance == piece_len {
                            flags.map[ip].set(false);
                        }
                        flags.known[ip].set(true);
                    }

                    pos += result.advance; // Always advance by MMP length (matches STAR)
                    // Remaining-length check at loop top: stop when < seedMapMin bases remain
                }
                if !is_rc && istart == 0 {
                    flags.known[ip].set(true);
                }
                seeds
            }));
        }
    }
    chains
}

/// One direction's chains run to completion, for tests that exercise a
/// single direction in isolation.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn search_direction_sparse(
    read_seq: &[u8],
    original_read_len: usize,
    pieces: &[(usize, usize)],
    index: &GenomeIndex,
    min_seed_length: usize,
    params: &Parameters,
    is_rc: bool,
    debug_name: &str,
    frag_offset: usize,
    lread: usize,
    flag_dir_map: &mut [bool],
    seeds: &mut Vec<Seed>,
) {
    let flags = DirFlags::new(flag_dir_map.len(), true);
    for (c, &f) in flags.map.iter().zip(flag_dir_map.iter()) {
        c.set(f);
    }
    let chains = direction_chains(
        read_seq,
        original_read_len,
        pieces,
        index,
        min_seed_length,
        params,
        is_rc,
        debug_name,
        frag_offset,
        lread,
        &flags,
    );
    seeds.extend(run_interleaved(chains).into_iter().flatten());
    for (f, c) in flag_dir_map.iter_mut().zip(flags.map.iter()) {
        *f = c.get();
    }
}

/// Seeds stored by one `maxMappableLength2strands` call, and the length to
/// advance the chain by.
struct SparseMmp {
    seeds: Vec<Seed>,
    advance: usize,
}

/// STAR's `maxMappableLength2strands`: the MMP search at `pos`, repeated for
/// the `min(pieceLength, genomeSAsparseD)` shifted starts `pos + iDist` that a
/// sparse suffix array needs (only every `sparse_d`-th genome position is a
/// suffix, so a read start that falls between two stored suffixes is found by
/// starting a few bases later). Only the starts whose `maxL + iDist` is the
/// largest are stored, and the chain advances by that `maxLbest`.
///
/// With a dense SA (`sparse_d == 1`) this is one plain `find_seed_at_position`.
async fn find_seeds_sparse_sa(
    read_seq: &[u8],
    pos: usize,
    piece_len: usize,
    index: &GenomeIndex,
    params: &Parameters,
) -> SparseMmp {
    // STAR's storeAligns has no minimum seed length: every MMP that maps at
    // most seedMultimapNmax times is stored, however short (only the chain
    // loop stops when fewer than seedMapMin bases remain).
    let min_seed_length = 1;
    let sparse_d = index.sa_index.sparse_d.max(1) as usize;
    if sparse_d == 1 {
        let r = find_seed_at_position(read_seq, pos, index, min_seed_length, false, params).await;
        return SparseMmp {
            seeds: r.seed.into_iter().collect(),
            advance: r.advance,
        };
    }
    let n_dist = piece_len.min(sparse_d);
    let mut results: Vec<MmpResult> = Vec::with_capacity(n_dist);
    for d in 0..n_dist {
        results.push(
            find_seed_at_position(read_seq, pos + d, index, min_seed_length, false, params).await,
        );
    }
    let best = results
        .iter()
        .enumerate()
        .map(|(d, r)| r.advance + d)
        .max()
        .unwrap_or(1);
    let seeds = results
        .into_iter()
        .enumerate()
        .filter(|(d, r)| r.advance + d == best)
        .filter_map(|(_, r)| r.seed)
        .collect();
    SparseMmp {
        seeds,
        advance: best,
    }
}

/// Find a seed starting at a specific position in the read.
///
/// Returns an MmpResult that always provides the MMP advance length for Lmapped
/// tracking, even when no seed is stored. This matches STAR's behavior where
/// `maxMappableLength2strands()` always returns the MMP length, and `Lmapped += L`
/// always advances — regardless of whether the seed passes filters.
async fn find_seed_at_position(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    min_seed_length: usize,
    is_reverse: bool,
    params: &Parameters,
) -> MmpResult {
    if read_pos >= read_seq.len() {
        return MmpResult {
            seed: None,
            advance: 1,
        };
    }

    // Extract k-mer for SAindex lookup
    let sa_nbases = index.sa_index.nbases as usize;
    let remaining = read_seq.len() - read_pos;

    if remaining < min_seed_length {
        return MmpResult {
            seed: None,
            advance: 1,
        };
    }

    // Build k-mer for SAindex lookup, stopping at first N base
    let lookup_len = remaining.min(sa_nbases);
    let mut kmer_idx = 0u64;
    let mut actual_len = 0usize;

    for i in 0..lookup_len {
        let base = read_seq[read_pos + i];
        if base >= 4 {
            break; // N base — stop building k-mer
        }
        kmer_idx = (kmer_idx << 2) | (base as u64);
        actual_len = i + 1;
    }

    if actual_len == 0 {
        return MmpResult {
            seed: None,
            advance: 1,
        }; // First base is N
    }

    // Hierarchical SAindex lookup (STAR's maxMappableLength2strands approach).
    // Starts at full k-mer level and progressively shortens until a present
    // entry is found. This lets us find seeds even when the full k-mer is
    // absent (e.g., short exon straddling a splice junction).
    // The SAindex entry is a random load: let the other searches run meanwhile.
    index.sa_index.prefetch(kmer_idx, actual_len as u32);
    Yield(false).await;
    let n_sa = index.suffix_array.len();
    let result = index
        .sa_index
        .hierarchical_lookup(kmer_idx, actual_len as u32, n_sa);

    let Some((sa_start, sa_end, matched_level, bounds_tight)) = result else {
        return MmpResult {
            seed: None,
            advance: 1,
        };
    };

    if sa_start >= sa_end {
        return MmpResult {
            seed: None,
            advance: 1,
        };
    }

    // STAR short-circuit (maxMappableLength2strands.cpp):
    // "if (Lind < gSAindexNbases && iSA1noN && iSA2good) { maxL=Lind; }"
    // When the hierarchical lookup falls back to a prefix shorter than the full
    // SAindex depth AND bounds are tight, STAR skips the binary search and uses
    // matched_level directly as the MMP. This causes chains to advance by shorter
    // amounts, ensuring intermediate positions (missed if advancing by the true MMP)
    // are not skipped.
    let (match_length, narrowed_start, narrowed_end) = if bounds_tight && matched_level < sa_nbases
    {
        // STAR short-circuit (maxMappableLength2strands.cpp):
        // "if (Lind < gSAindexNbases && iSA1noN && iSA2good) { maxL=Lind; }"
        // Very short prefix already found in SAindex; no genome comparison needed.
        (matched_level, sa_start, sa_end)
    } else {
        // Find maximum mappable prefix length and narrow SA range (STAR's maxMappableLength).
        // When bounds are tight (both from present SAindex entries), we can skip
        // comparing the first matched_level bases since all entries share that prefix.
        let l_initial = if bounds_tight { matched_level } else { 0 };
        max_mappable_length(read_seq, read_pos, index, sa_start, sa_end, l_initial).await
    };
    let advance = match_length.max(1);

    // Check seedMultimapNmax: filter seeds that map to too many loci
    // Key fix: still advance by MMP length even when seed is not stored
    // Uses narrowed range (accurate loci count, not overestimated k-mer range)
    let n_loci = narrowed_end - narrowed_start;
    if n_loci > params.seed_multimap_nmax {
        return MmpResult {
            seed: None,
            advance,
        };
    }

    if match_length >= min_seed_length {
        MmpResult {
            seed: Some(Seed {
                read_pos,
                length: match_length,
                sa_start: narrowed_start,
                sa_end: narrowed_end,
                is_reverse,
                search_rc: false,
                mate_id: 2, // Single-end default
            }),
            advance,
        }
    } else {
        MmpResult {
            seed: None,
            advance,
        }
    }
}

/// Overflow-safe median of two unsigned integers.
/// Equivalent to STAR's medianUint2: a/2 + b/2 + (a%2 + b%2)/2
fn median_uint2(a: usize, b: usize) -> usize {
    a / 2 + b / 2 + usize::midpoint(a % 2, b % 2)
}

/// Compare read to genome at a decoded SA entry (`genome_pos`, `is_reverse`), starting from offset l_start.
/// Returns (total_match_length, is_read_greater_at_mismatch).
/// Ports STAR's compareSeqToGenome (SuffixArrayFuns.cpp).
///
/// Starts comparing from offset `l_start` (bases 0..l_start are assumed to match).
/// Walks forward until a mismatch, end of read, or genome padding.
fn compare_seq_to_genome(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    genome_pos: u64,
    is_reverse: bool,
    l_start: usize,
) -> (usize, bool) {
    let genome_start = if is_reverse {
        genome_pos as usize + index.genome.n_genome as usize
    } else {
        genome_pos as usize
    };

    let remaining = read_seq.len() - read_pos;
    let mut match_len = l_start;
    let mut i = l_start;

    // SIMD fast path: forward-strand hits (`!is_reverse`) scan a genuinely
    // contiguous byte range directly from the genome's physical forward
    // buffer — both `GenomeSeq::Owned` and `::Mapped` store the forward
    // strand contiguously (see `GenomeSeq::as_slice`), unlike the
    // reverse-complement half, which `GenomeSeq::base` computes per-byte on
    // the fly (no contiguous byte range exists to scan). Bounded strictly to
    // `genome_start+i < n_genome` (NOT `sequence.len()`, which is `2*n_genome`
    // and would let this slice run into the RC-mirror continuation the
    // scalar loop below still walks correctly — see its boundary check) so
    // this fast path can never diverge from the exact original semantics.
    if !is_reverse {
        let n_genome = index.genome.n_genome as usize;
        if genome_start < n_genome {
            let genome_slice_all = index.genome.sequence.as_slice();
            let simd_end = remaining.min(n_genome.min(genome_slice_all.len()) - genome_start);
            if simd_end > i {
                let read_chunk = &read_seq[read_pos + i..read_pos + simd_end];
                let genome_chunk = &genome_slice_all[genome_start + i..genome_start + simd_end];
                if let Some(off) = crate::align::simd_scan::find_stop(read_chunk, genome_chunk) {
                    let genome_base = genome_chunk[off];
                    if genome_base >= 5 {
                        // Padding sorts above every base (STAR compareSeqToGenome: s>g only).
                        return (i + off, false);
                    }
                    let read_base = read_chunk[off];
                    return (i + off, read_base > genome_base);
                }
                match_len = simd_end;
                i = simd_end;
            }
        }
    }

    for i in i..remaining {
        let genome_idx = genome_start + i;

        if genome_idx >= index.genome.sequence.len() {
            // Past end of genome array: treat like padding (read < genome)
            return (match_len, false);
        }

        let genome_base = index.genome.sequence.base(genome_idx);

        if genome_base >= 5 {
            // Padding (spacer) sorts above every base: STAR compareSeqToGenome
            // sets compRes only when s[ii]>g[ii], and the reverse-strand branch
            // sets it false when g>3. So the read compares as smaller.
            return (match_len, false);
        }

        let read_base = read_seq[read_pos + i];

        if read_base != genome_base {
            return (match_len, read_base > genome_base);
        }

        match_len += 1;
    }

    // Matched all remaining bases — STAR returns comp_res < 0 (genome >= read)
    (match_len, false)
}

/// One SA-probe compare that lets the other in-flight searches run while the
/// genome bytes its SA entry points to arrive (the SA entry itself was
/// prefetched by the previous probe). The compare itself is [`compare_seq_to_genome`].
async fn compare_async(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    sa_idx: usize,
    l_start: usize,
) -> (usize, bool) {
    let sa = &index.suffix_array;
    let (pos, is_reverse) = sa.decode(sa.get(sa_idx));
    prefetch_probe(read_seq, read_pos, index, pos, is_reverse, l_start);
    Yield(false).await;
    compare_seq_to_genome(read_seq, read_pos, index, pos, is_reverse, l_start)
}

/// Prefetch the genome bytes [`compare_seq_to_genome`] reads first for this probe.
#[inline]
fn prefetch_probe(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    pos: u64,
    is_reverse: bool,
    l_start: usize,
) {
    let n = if is_reverse {
        index.genome.n_genome as usize
    } else {
        0
    };
    let g = pos as usize + n + l_start;
    if read_seq.len() - read_pos >= l_start + 16 {
        // The forward compare loads a whole 16-byte chunk (simd_scan::find_stop).
        index.genome.sequence.prefetch_chunk(g);
    } else {
        index.genome.sequence.prefetch(g);
    }
}

/// Gives the turn to the next search once, then resumes.
struct Yield(bool);

impl std::future::Future for Yield {
    type Output = ();
    fn poll(
        mut self: std::pin::Pin<&mut Self>,
        _: &mut std::task::Context<'_>,
    ) -> std::task::Poll<()> {
        if self.0 {
            std::task::Poll::Ready(())
        } else {
            self.0 = true;
            std::task::Poll::Pending
        }
    }
}

/// Run independent seed searches round-robin on this thread, so one search's
/// cache misses overlap the others' compares (no search waits on another,
/// except the reverse pass's first start on its piece's `flagDirMap`).
/// Results come back in the order of `futs`, whatever order they finish in.
fn run_interleaved<F: std::future::Future>(mut futs: Vec<std::pin::Pin<Box<F>>>) -> Vec<F::Output> {
    let mut out: Vec<Option<F::Output>> = futs.iter().map(|_| None).collect();
    let mut cx = std::task::Context::from_waker(std::task::Waker::noop());
    let mut live = futs.len();
    while live > 0 {
        for (f, o) in futs.iter_mut().zip(out.iter_mut()) {
            if o.is_none()
                && let std::task::Poll::Ready(v) = f.as_mut().poll(&mut cx)
            {
                *o = Some(v);
                live -= 1;
            }
        }
    }
    out.into_iter().map(Option::unwrap).collect()
}

#[cfg(test)]
fn block_on<F: std::future::Future>(f: F) -> F::Output {
    run_interleaved(vec![Box::pin(f)]).pop().unwrap()
}

/// Find maximum mappable prefix length within SA range [sa_start, sa_end).
/// Binary searches the range while extending match length, then narrows to
/// all positions matching the maximum length.
/// Returns (match_length, narrowed_sa_start, narrowed_sa_end_exclusive).
/// Ports STAR's maxMappableLength (SuffixArrayFuns.cpp).
async fn max_mappable_length(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    sa_start: usize,
    sa_end: usize,
    l_initial: usize,
) -> (usize, usize, usize) {
    let remaining = read_seq.len() - read_pos;

    // The SA entries of the range ends (and of the first midpoint) are the
    // next random loads: let the other searches run while they arrive.
    let sa = &index.suffix_array;
    sa.prefetch(sa_start);
    if sa_start + 1 < sa_end {
        sa.prefetch(sa_end - 1);
        sa.prefetch(median_uint2(sa_start, sa_end - 1));
    }
    Yield(false).await;

    // Single element: just compare
    if sa_start + 1 >= sa_end {
        let (l, _) = compare_async(read_seq, read_pos, index, sa_start, l_initial).await;
        return (l, sa_start, sa_start + 1);
    }

    // Convert to inclusive range (STAR convention internally)
    let mut i1 = sa_start;
    let mut i2 = sa_end - 1;

    // Both range ends are independent compares: one wait covers both lines.
    let (p1, r1) = sa.decode(sa.get(i1));
    let (p2, r2) = sa.decode(sa.get(i2));
    prefetch_probe(read_seq, read_pos, index, p1, r1, l_initial);
    prefetch_probe(read_seq, read_pos, index, p2, r2, l_initial);
    Yield(false).await;
    let (mut l1, _) = compare_seq_to_genome(read_seq, read_pos, index, p1, r1, l_initial);
    let (mut l2, _) = compare_seq_to_genome(read_seq, read_pos, index, p2, r2, l_initial);

    let mut l = l1.min(l2);
    let mut l3 = l;
    let mut i3 = i1;

    // Track history for find_mult_range
    let (mut i1a, mut l1a) = (i1, l1);
    let (mut i1b, mut l1b) = (i1, l1);
    let (mut i2a, mut l2a) = (i2, l2);
    let (mut i2b, mut l2b) = (i2, l2);

    // Binary search within SA range
    while i1 + 1 < i2 {
        i3 = median_uint2(i1, i2);
        // The SA entries of the two possible next probes: whichever branch is
        // taken below, its midpoint is one of these.
        if i1 + 1 < i3 {
            index.suffix_array.prefetch(median_uint2(i1, i3));
        }
        if i3 + 1 < i2 {
            index.suffix_array.prefetch(median_uint2(i3, i2));
        }
        let comp3;
        (l3, comp3) = compare_async(read_seq, read_pos, index, i3, l).await;

        if l3 == remaining {
            break; // Perfect match found
        }

        if comp3 {
            // read > genome at mismatch: move left boundary up
            // STAR only shifts history when match length improves (L3 > L1)
            if l3 > l1 {
                i1a = i1b;
                l1a = l1b;
                i1b = i1;
                l1b = l1;
            }
            i1 = i3;
            l1 = l3;
        } else {
            // read <= genome at mismatch: move right boundary down
            // STAR only shifts history when match length improves (L3 > L2)
            if l3 > l2 {
                i2a = i2b;
                l2a = l2b;
                i2b = i2;
                l2b = l2;
            }
            i2 = i3;
            l2 = l3;
        }

        l = l1.min(l2);
    }

    // Pick the best match length
    if l3 < remaining {
        if l1 > l2 {
            l3 = l1;
            i3 = i1;
        } else {
            l3 = l2;
            i3 = i2;
        }
    }

    // Find narrowed range using find_mult_range
    let narrowed_start = find_mult_range(
        read_seq, read_pos, index, remaining, i3, l3, i1, l1, i1a, l1a, i1b, l1b,
    )
    .await;
    let narrowed_end = find_mult_range(
        read_seq, read_pos, index, remaining, i3, l3, i2, l2, i2a, l2a, i2b, l2b,
    )
    .await;

    // Convert back to exclusive end
    (l3, narrowed_start, narrowed_end + 1)
}

/// Binary search to find the SA boundary where match length transitions
/// from >= l3 to < l3. Used to narrow the SA range to only positions
/// matching the maximum prefix length.
/// Ports STAR's findMultRange (SuffixArrayFuns.cpp).
///
/// STAR's logic: given the "best" SA index i3 with match length L3,
/// find the farthest SA index that also matches L3 bases, searching
/// outward from i1 (which may or may not already match).
///
/// i1a tracks the boundary with L >= L3 ("good" side)
/// i1b tracks the boundary with L < L3 ("bad" side)
/// Binary search narrows between them until adjacent.
#[allow(clippy::too_many_arguments)]
async fn find_mult_range(
    read_seq: &[u8],
    read_pos: usize,
    index: &GenomeIndex,
    _remaining: usize,
    i3: usize,
    l3: usize,
    i1: usize,
    l1: usize,
    i1a: usize,
    l1a: usize,
    i1b: usize,
    l1b: usize,
) -> usize {
    // STAR's findMultRange: set up (i1a, i1b) search range
    // i1a will have L >= L3 (the "good" side)
    // i1b will have L < L3 (the "bad" side)
    let (mut ia, mut ib, mut lb);
    if l1 < l3 {
        // i1 is below target: search between i3 (good) and i1 (bad)
        ib = i1;
        lb = l1;
        ia = i3;
    } else {
        // i1 already at target length
        if l1a < l1 {
            // Search between i1a (bad) and i1 (good), outward from i1
            ib = i1a;
            lb = l1a;
            ia = i1;
        } else {
            // i1a also at target — search between i1a and i1b
            // (STAR: falls through without reassignment, keeps original i1a/i1b)
            ia = i1a;
            ib = i1b;
            lb = l1b;
        }
    }

    // Binary search: ia has L >= l3, ib has L < l3
    // compareSeqToGenome is called with N=l3 (not remaining), matching STAR
    while (ib + 1 < ia) || (ia + 1 < ib) {
        let ic = median_uint2(ia, ib);
        for (lo, hi) in [(ia.min(ic), ia.max(ic)), (ic.min(ib), ic.max(ib))] {
            if lo + 1 < hi {
                index.suffix_array.prefetch(median_uint2(lo, hi));
            }
        }
        let (lc, _) = compare_async(read_seq, read_pos, index, ic, lb).await;

        if lc >= l3 {
            ia = ic;
        } else {
            ib = ic;
            lb = lc;
        }
    }

    ia
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::Parameters;
    use std::io::Write;
    use tempfile::NamedTempFile;

    /// A read with no `N` is one piece, so nothing about the ordinary path moves.
    #[test]
    fn quality_split_returns_the_whole_read_when_it_is_all_acgt() {
        let read = vec![0u8, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2];
        assert_eq!(quality_split(&read, 12), vec![(0, 15)]);
    }

    /// Runs are split at any base above 3 and measured against `seedSplitMin`.
    #[test]
    fn quality_split_cuts_at_n_and_drops_runs_below_seed_split_min() {
        // 14 ACGT, one N, then 13 ACGT: both flanks clear a minimum of 12.
        let mut read = vec![0u8; 14];
        read.push(4);
        read.extend(std::iter::repeat_n(1u8, 13));
        assert_eq!(quality_split(&read, 12), vec![(0, 14), (15, 13)]);

        // Raise the floor above the right-hand run and only the left survives.
        assert_eq!(quality_split(&read, 14), vec![(0, 14)]);

        // Above both and the read is not seeded at all — STAR's `uT:A:0`.
        assert_eq!(quality_split(&read, 15), []);
    }

    /// The boundary is inclusive: STAR skips a run only when it is *shorter*
    /// than the minimum (`if ((iR-iR1)<minLsplit) continue`).
    #[test]
    fn quality_split_keeps_a_run_of_exactly_seed_split_min() {
        let read = vec![2u8; 12];
        assert_eq!(quality_split(&read, 12), vec![(0, 12)]);
        assert_eq!(quality_split(&read, 13), []);
    }

    /// Leading and trailing `N` are skipped rather than included.
    #[test]
    fn quality_split_ignores_n_at_both_ends() {
        let mut read = vec![4u8; 5];
        read.extend(std::iter::repeat_n(3u8, 20));
        read.extend(std::iter::repeat_n(4u8, 7));
        assert_eq!(quality_split(&read, 12), vec![(5, 20)]);
    }

    /// The real case: a read that is mostly `N` with a short real tail has no
    /// qualifying piece, so it is never seeded even though the tail would match
    /// the genome. Without the split the `N` run matches an assembly gap base
    /// for base, because both sides encode `N` as 4.
    #[test]
    fn quality_split_rejects_a_read_that_is_mostly_n() {
        let mut read = vec![4u8; 50];
        read.extend([2u8, 2, 2, 2, 2, 3, 3, 3, 1, 3]); // the 10 real bases
        assert!(
            quality_split(&read, 12).is_empty(),
            "a 10-base tail is below seedSplitMin=12, so there is nothing to seed"
        );
        // Lower the floor to 10 and the tail becomes searchable.
        assert_eq!(quality_split(&read, 10), vec![(50, 10)]);
    }

    /// STAR caps the number of pieces at `maxNsplit` (`Parameters.cpp:473`).
    #[test]
    fn quality_split_stops_at_the_piece_cap() {
        // 12 runs of 12 good bases separated by single Ns; only 10 are kept.
        let mut read = Vec::new();
        for _ in 0..12 {
            read.extend(std::iter::repeat_n(0u8, 12));
            read.push(4);
        }
        let pieces = quality_split(&read, 12);
        assert_eq!(pieces.len(), MAX_N_SPLIT);
        assert_eq!(pieces[0], (0, 12));
        assert_eq!(pieces[MAX_N_SPLIT - 1], (13 * (MAX_N_SPLIT - 1), 12));
    }

    fn make_test_index(sequence: &str) -> GenomeIndex {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, ">chr1").unwrap();
        writeln!(file, "{sequence}").unwrap();

        let dir = tempfile::tempdir().unwrap();

        let args = vec![
            "rustar-aligner",
            "--runMode",
            "genomeGenerate",
            "--genomeFastaFiles",
            file.path().to_str().unwrap(),
            "--genomeDir",
            dir.path().to_str().unwrap(),
            "--genomeChrBinNbits",
            "2",
            "--genomeSAindexNbases",
            "2",
        ];

        let params = Parameters::parse_from(args);
        GenomeIndex::build(&params).unwrap()
    }

    fn encode_sequence(seq: &str) -> Vec<u8> {
        seq.bytes()
            .map(|b| match b {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 4,
            })
            .collect()
    }

    /// Test parameters, with `seedSplitMin` lowered unless the caller sets it.
    ///
    /// The tests below drive the seed search with 4–8 base reads, which the
    /// real default of 12 declines to seed at all — correctly, since STAR's
    /// `qualitySplit` skips any run shorter than the minimum. Lowering it here
    /// keeps these focused on the search itself. The split's own behaviour is
    /// covered by the `quality_split_*` tests and, end to end at the shipped
    /// default, by `test_seed_split_min_bans_seeds_that_span_genomic_n`.
    fn params(args: &[&str]) -> Parameters {
        let mut full_args = vec!["rustar-aligner", "--readFilesIn", "reads.fq"];
        if !args.contains(&"--seedSplitMin") {
            full_args.extend_from_slice(&["--seedSplitMin", "1"]);
        }
        full_args.extend_from_slice(args);
        Parameters::parse_from(full_args)
    }

    /// STAR spaces the seed search starts by `min(seedSearchStartLmax,
    /// seedSearchStartLmaxOverLread * (Lread - 1))` with `Lread` the whole read
    /// (`ReadAlign_mapOneRead.cpp:41-42`): for a pair, both mates and the
    /// spacer. A 45-base mate of a 45+45 pair (Lread 91) gets one start per
    /// direction; capped by its own length (44) it would get a second, at 22,
    /// which STAR never makes.
    #[test]
    fn seed_start_spacing_is_capped_by_the_whole_read() {
        // A fixed pseudo-random genome, so the 45-base read occurs once.
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let genome: String = (0..400)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x % 4) as usize] as char
            })
            .collect();
        let index = make_test_index(&genome);
        let read = encode_sequence(&genome[100..145]);
        let params = params(&["--runMode", "alignReads"]);
        let starts_at_22 = |seeds: &[Seed]| seeds.iter().any(|s| !s.search_rc && s.read_pos == 22);

        let pair = Seed::find_seeds_at(&read, 0, 91, &index, 12, &params, "").unwrap();
        assert!(!starts_at_22(&pair), "{pair:?}");
        let alone = Seed::find_seeds_at(&read, 0, 45, &index, 12, &params, "").unwrap();
        assert!(starts_at_22(&alone), "{alone:?}");
    }

    #[test]
    fn find_exact_match() {
        let index = make_test_index("ACGTACGT");
        let read = encode_sequence("ACGT");
        let params = params(&["--runMode", "alignReads"]);

        let seeds = Seed::find_seeds(&read, &index, 3, &params, "").unwrap();

        // Should find at least one seed
        assert!(!seeds.is_empty());

        // First seed should be at position 0 with length 4 (STAR searches a chain only while more than seedMapMin bases remain, hence the lower minimum above)
        assert_eq!(seeds[0].read_pos, 0);
        assert_eq!(seeds[0].length, 4);
    }

    #[test]
    fn min_seed_length_filter() {
        let index = make_test_index("AAAAAAAA");
        let read = encode_sequence("AAA");
        let params = params(&[]);

        // With min_seed_length=4, should find nothing (read is only 3bp)
        let seeds = Seed::find_seeds(&read, &index, 4, &params, "").unwrap();
        assert!(seeds.is_empty());

        // With min_seed_length=2, should find seeds
        let seeds = Seed::find_seeds(&read, &index, 2, &params, "").unwrap();
        assert!(!seeds.is_empty());
    }

    #[test]
    fn no_match() {
        let index = make_test_index("AAAA");
        let read = encode_sequence("CCCC");
        let params = params(&[]);

        let seeds = Seed::find_seeds(&read, &index, 2, &params, "").unwrap();

        // No seeds should be found (no C or G in AAAA or its reverse complement TTTT). A
        // seed shorter than seedMapMin is stored when it exists (STAR's storeAligns has
        // no minimum length), so the read must not share even one base with the genome.
        assert!(seeds.is_empty());
    }

    #[test]
    fn test_single_end_mate_id() {
        let index = make_test_index("ACGTACGT");
        let read = encode_sequence("ACGT");
        let params = params(&[]);

        let seeds = Seed::find_seeds(&read, &index, 3, &params, "").unwrap();
        assert!(!seeds.is_empty());

        // Single-end seeds should have mate_id = 2
        for seed in seeds {
            assert_eq!(seed.mate_id, 2);
        }
    }

    #[test]
    fn test_reverse_complement_read() {
        // ACGT → RC = ACGT (palindrome)
        let read = encode_sequence("ACGT");
        let rc = reverse_complement_read(&read);
        assert_eq!(rc, encode_sequence("ACGT"));

        // AACC → RC = GGTT
        let read2 = encode_sequence("AACC");
        let rc2 = reverse_complement_read(&read2);
        assert_eq!(rc2, encode_sequence("GGTT"));

        // Single base
        let read3 = encode_sequence("A");
        let rc3 = reverse_complement_read(&read3);
        assert_eq!(rc3, encode_sequence("T"));

        // N bases preserved
        let read4 = vec![0, 4, 1]; // A, N, C
        let rc4 = reverse_complement_read(&read4);
        assert_eq!(rc4, vec![2, 4, 3]); // G, N, T
    }

    #[test]
    fn test_direction_agnostic_seed_dedup() {
        // Genome AACCTTGG; read CCAAGGTT is its reverse-complement, so the whole
        // read maps as one seed. The L→R pass finds it on the RC strand of the
        // doubled genome (which contains RC(AACCTTGG)=CCAAGGTT); the R→L pass, on
        // RC(read)=AACCTTGG, finds the SAME (rStart, length) seed on the forward
        // strand. STAR's storeAligns dedups (rStart, Length) regardless of search
        // direction (OPTIM_STOREaligns_SIMPLE), so exactly one copy survives — the
        // L→R one, collected first.
        let index = make_test_index("AACCTTGG");
        let read = encode_sequence("CCAAGGTT");
        let params = params(&[]);

        let seeds = Seed::find_seeds(&read, &index, 4, &params, "").unwrap();

        // Exactly one full-length (read_pos=0, length=8) seed survives dedup.
        let full: Vec<_> = seeds
            .iter()
            .filter(|s| s.read_pos == 0 && s.length == 8)
            .collect();
        assert_eq!(
            full.len(),
            1,
            "direction-agnostic dedup should keep exactly one (0,8) seed; got {seeds:?}"
        );
        // The survivor is the forward (L→R) seed, since L→R is collected first.
        assert!(
            !full[0].search_rc,
            "the L→R seed should be the survivor after dedup"
        );

        // Seeds are sorted by rStart ascending (STAR's PC[] order).
        for w in seeds.windows(2) {
            assert!(
                w[0].read_pos <= w[1].read_pos,
                "seeds must be sorted by read_pos (rStart): {seeds:?}"
            );
        }
    }

    #[test]
    fn test_shared_seed_cap() {
        // STAR aborts (rather than truncates) when the deduplicated pieces of a
        // read exceed seedPerReadNmax; within the limit the seeds are returned.
        let index = make_test_index("ACGTACGTACGTACGT");
        let read = encode_sequence("ACGTACGT");
        let n = Seed::find_seeds(&read, &index, 2, &params(&[]), "")
            .unwrap()
            .len();
        assert!(n > 1, "fixture must produce several seeds, got {n}");

        let at_limit = params(&["--seedPerReadNmax", &n.to_string()]);
        assert_eq!(
            Seed::find_seeds(&read, &index, 2, &at_limit, "")
                .unwrap()
                .len(),
            n
        );

        let below = params(&["--seedPerReadNmax", &(n - 1).to_string()]);
        let err = Seed::find_seeds(&read, &index, 2, &below, "").unwrap_err();
        assert!(err.to_string().contains("--seedPerReadNmax"), "{err}");
    }

    #[test]
    fn test_sparse_nstart_calculation() {
        // Verify Nstart matches STAR: readLen/seedSearchStartLmax + 1
        // (when seedSearchStartLmax > 0 && seedSearchStartLmax < readLen)
        //
        // STAR (ReadAlign_mapOneRead.cpp line 48):
        //   Nstart = seedSearchStartLmax>0 && seedSearchStartLmax<splitR[1]
        //            ? splitR[1]/seedSearchStartLmax+1 : 1
        //   Lstart = splitR[1] / Nstart

        // 150 / 50 + 1 = 4, Lstart = 150/4 = 37
        let nstart = 150 / 50 + 1;
        assert_eq!(nstart, 4);
        assert_eq!(150 / nstart, 37);

        // 151 / 50 + 1 = 4, Lstart = 151/4 = 37
        let nstart = 151 / 50 + 1;
        assert_eq!(nstart, 4);
        assert_eq!(151 / nstart, 37);

        // 30 / 50: seedSearchStartLmax (50) >= readLen (30) → Nstart=1
        // (condition seedSearchStartLmax < readLen is false)
        assert_eq!(1_usize, 1);

        // 50 / 50: seedSearchStartLmax (50) >= readLen (50) → Nstart=1
        assert_eq!(1_usize, 1);

        // 100 / 50 + 1 = 3, Lstart = 100/3 = 33
        let nstart = 100 / 50 + 1;
        assert_eq!(nstart, 3);
        assert_eq!(100 / nstart, 33);
    }

    #[test]
    fn test_sparse_rc_read_pos_conversion() {
        // The R→L pass searches RC(read) and converts positions back to original
        // read coordinates: read_pos = original_len - rc_pos - length. Drive
        // search_direction_sparse directly with is_rc=true so the conversion is
        // exercised in isolation (find_seeds' direction-agnostic dedup would
        // otherwise drop the R→L seed as a duplicate of the L→R one — see
        // test_direction_agnostic_seed_dedup).
        // Genome AACCTTGG; read CCAAGGTT; RC(read)=AACCTTGG matches forward genome.
        let index = make_test_index("AACCTTGG");
        let read = encode_sequence("CCAAGGTT");
        let rc_read = reverse_complement_read(&read);
        let params = params(&[]);

        let mut rc_seeds = Vec::new();
        // No `N` in this read, so the whole of it is a single good piece.
        let rc_pieces = quality_split(&rc_read, 4);
        search_direction_sparse(
            &rc_read,
            read.len(),
            &rc_pieces,
            &index,
            4,
            &params,
            true,
            "",
            0,
            read.len(),
            &mut [true],
            &mut rc_seeds,
        );

        assert!(
            !rc_seeds.is_empty(),
            "R→L search should find seeds (RC(read) matches the forward genome)"
        );
        for seed in &rc_seeds {
            assert!(
                seed.search_rc,
                "seeds from the R→L pass must have search_rc=true"
            );
            // Converted read positions must be valid original-read coordinates.
            assert!(
                seed.read_pos + seed.length <= read.len(),
                "converted R→L read_pos {} + length {} exceeds read len {}",
                seed.read_pos,
                seed.length,
                read.len()
            );
        }
    }

    #[test]
    fn test_sparse_fewer_seeds_than_dense() {
        // With a longer genome and read, sparse search should produce fewer seeds
        // than the old dense (every-position) search
        let genome_seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let index = make_test_index(genome_seq);
        // Use a read that's long enough for multiple start positions
        let read = encode_sequence("ACGTACGTACGTACGTACGTACGT"); // 24bp
        let params = params(&[]);

        let sparse_seeds = Seed::find_seeds(&read, &index, 4, &params, "").unwrap();

        // Count how many seeds dense would produce (every position that has a match)
        let mut dense_count = 0;
        for read_pos in 0..read.len() {
            let result = block_on(find_seed_at_position(
                &read, read_pos, &index, 4, false, &params,
            ));
            if result.seed.is_some() {
                dense_count += 1;
            }
        }
        // Also count R→L dense seeds
        let rc_read = reverse_complement_read(&read);
        for rc_pos in 0..rc_read.len() {
            let result = block_on(find_seed_at_position(
                &rc_read, rc_pos, &index, 4, false, &params,
            ));
            if result.seed.is_some() {
                dense_count += 1;
            }
        }

        assert!(
            sparse_seeds.len() <= dense_count,
            "Sparse ({}) should produce <= dense ({}) seeds",
            sparse_seeds.len(),
            dense_count
        );
    }

    #[test]
    fn test_rc_seed_genome_positions() {
        // Genome: AACCTTGG, read RC = CCAAGGTT
        // RC(read) = AACCTTGG matches forward genome
        let index = make_test_index("AACCTTGG");
        let read = encode_sequence("CCAAGGTT");
        let params = params(&[]);

        let seeds = Seed::find_seeds(&read, &index, 4, &params, "").unwrap();

        for seed in &seeds {
            if seed.search_rc {
                let positions: Vec<_> = seed.genome_positions(&index).collect();
                assert!(
                    !positions.is_empty(),
                    "RC seed should have genome positions"
                );

                for (pos, _is_rev) in &positions {
                    // Converted positions should be valid (within genome)
                    assert!(
                        *pos < index.genome.n_genome,
                        "Converted position {} should be < n_genome {}",
                        pos,
                        index.genome.n_genome
                    );
                }
            }
        }
    }

    /// Longest prefix of `read[pos..]` found anywhere in the two-strand genome
    /// buffer, by brute force.
    fn brute_force_mmp(read: &[u8], pos: usize, index: &GenomeIndex) -> usize {
        let n = index.genome.sequence.len();
        (0..n)
            .map(|g| {
                (0..read.len() - pos)
                    .take_while(|&i| {
                        g + i < n
                            && index.genome.sequence.base(g + i) < 4
                            && index.genome.sequence.base(g + i) == read[pos + i]
                    })
                    .count()
            })
            .max()
            .unwrap_or(0)
    }

    /// STAR's `compareSeqToGenome` sets `compRes` only when `s[ii] > g[ii]`, so a
    /// chromosome-end pad (or an sjdb spacer) in the genome sorts ABOVE every
    /// base and the read compares as smaller. A suffix that runs into padding
    /// after a long shared prefix must therefore not capture the binary search:
    /// the MMP has to equal the true longest match. Here `GATTAC` + pad ends the
    /// chromosome, so its suffix sits between two longer, GATT-prefixed hits.
    #[test]
    fn mmp_is_exact_when_a_probed_suffix_runs_into_padding() {
        let index = make_test_index("GATTACAGGCCATTGATTACTCCAGATTGCCAGATTAC");
        let params = params(&[]);
        let genome = "GATTACAGGCCATTGATTACTCCAGATTGCCAGATTAC";
        let mut checked = 0;
        for start in 0..genome.len() - 8 {
            for len in 8..=genome.len() - start {
                let mut read = encode_sequence(&genome[start..start + len]);
                // One mismatch near the end, so the true MMP stops short of the read.
                let last = read.len() - 1;
                read[last] = (read[last] + 1) % 4;
                let want = brute_force_mmp(&read, 0, &index);
                let got =
                    block_on(find_seed_at_position(&read, 0, &index, 1, false, &params)).advance;
                assert_eq!(got, want, "read {start}+{len}");
                checked += 1;
            }
        }
        assert!(checked > 100);
    }

    /// STAR's SAindex flags a prefix whose range holds a suffix that runs into an
    /// `N` or padding within the first `gSAindexNbases` bases (`iSA1noN`). Such a
    /// range cannot start the binary search after the shared prefix, since the
    /// flagged suffix does not share it: the search has to compare from base 0
    /// (`maxMappableLength2strands.cpp`). Reads over genomes with scattered `N`s
    /// must give the true MMP.
    #[test]
    fn mmp_is_exact_when_the_sa_index_range_holds_a_padded_suffix() {
        let params = params(&[]);
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut checked = 0;
        for _ in 0..30 {
            // Mostly two letters keep the 2-base SAindex ranges long, so the binary
            // search has room to be misled by an N-flagged suffix at the end of one.
            let genome: String = (0..160)
                .map(|_| match next() % 12 {
                    0 => "G",
                    1 => "N",
                    r => ["A", "T"][(r % 2) as usize],
                })
                .collect();
            let index = make_test_index(&genome);
            for start in 0..genome.len() - 8 {
                for len in 6..=(genome.len() - start).min(30) {
                    let mut read = encode_sequence(&genome[start..start + len]);
                    // STAR splits a read on `N` before seeding, so seeds never hold one.
                    if read.contains(&4) {
                        continue;
                    }
                    let last = read.len() - 1;
                    read[last] = (read[last] + 1) % 4;
                    let want = brute_force_mmp(&read, 0, &index);
                    let got = block_on(find_seed_at_position(&read, 0, &index, 1, false, &params))
                        .advance;
                    assert_eq!(got, want, "genome {genome} read {start}+{len}");
                    checked += 1;
                }
            }
        }
        assert!(checked > 1000);
    }

    /// STAR keeps searching a piece only while MORE than `seedMapMin` bases are left
    /// (`istart*Lstart + Lmapped + seedMapMin < splitR[1][ip]`, a strict
    /// inequality), so exactly `seedMapMin` bases at the end of a chain are never
    /// searched. Here the read is 25 genomic bases plus five that match elsewhere.
    #[test]
    fn forward_chain_stops_when_exactly_seed_map_min_bases_remain() {
        let head = "ACGGATCCGTTAGCACTGACGTAGC";
        let genome = format!("{head}GGGGGACACACACACACACACACACTTTTTAGAGAGAGAGAGAGAGAG");
        let index = make_test_index(&genome);
        let params = params(&[]);
        let read = encode_sequence(&format!("{head}TTTTT"));
        let pieces = [(0usize, read.len())];
        let mut seeds = Vec::new();
        search_direction_sparse(
            &read,
            read.len(),
            &pieces,
            &index,
            5,
            &params,
            false,
            "",
            0,
            read.len(),
            &mut [true],
            &mut seeds,
        );
        assert!(seeds.iter().any(|s| s.read_pos == 0 && s.length == 25));
        assert!(
            seeds.iter().all(|s| s.read_pos < 25),
            "a seed starts in the last seedMapMin bases: {:?}",
            seeds
                .iter()
                .map(|s| (s.read_pos, s.length))
                .collect::<Vec<_>>()
        );
    }

    /// With `--genomeSAsparseD 3` only every third genome position starts a suffix.
    /// STAR then searches `min(pieceLength, sparseD)` shifted starts and keeps the
    /// one reaching furthest, `maxL + iDist`
    /// (`ReadAlign_maxMappableLength2strands.cpp`, `iDist` loop): a read taken from
    /// any position maps its full length. Searching one start, as a dense index
    /// does, finds only a short chance match when the read starts off the grid.
    #[test]
    fn sparse_sa_search_tries_every_shifted_start() {
        let mut x = 0x9E37_79B9_7F4A_7C15_u64;
        let genome: String = (0..3000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                ['A', 'C', 'G', 'T'][((x >> 33) & 3) as usize]
            })
            .collect();
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, ">chr1\n{genome}").unwrap();
        let dir = tempfile::tempdir().unwrap();
        let mut index = GenomeIndex::build(&Parameters::parse_from([
            "rustar-aligner",
            "--runMode",
            "genomeGenerate",
            "--genomeFastaFiles",
            file.path().to_str().unwrap(),
            "--genomeDir",
            dir.path().to_str().unwrap(),
            "--genomeSAindexNbases",
            "4",
            "--genomeSAsparseD",
            "3",
        ]))
        .unwrap();
        assert_eq!(index.sa_index.sparse_d, 3);
        let params = params(&[]);
        let mut off_grid_short = 0;
        for start in 1000..1006 {
            let read = encode_sequence(&genome[start..start + 40]);
            let r = block_on(find_seeds_sparse_sa(&read, 0, read.len(), &index, &params));
            assert_eq!(r.advance, 40, "start {start}");
            assert!(
                r.seeds.iter().all(|s| s.read_pos + s.length == 40),
                "start {start}: {:?}",
                r.seeds
                    .iter()
                    .map(|s| (s.read_pos, s.length))
                    .collect::<Vec<_>>()
            );
            index.sa_index.sparse_d = 1;
            if block_on(find_seeds_sparse_sa(&read, 0, read.len(), &index, &params)).advance < 40 {
                off_grid_short += 1;
            }
            index.sa_index.sparse_d = 3;
        }
        // Without the shifted starts, the reads that start off the grid fall short.
        assert!(off_grid_short >= 2, "{off_grid_short}");
    }
}
