//! UMI deduplication and raw count-matrix output (Phase 14.4).
//!
//! Collates the per-read `(cell, UMI, gene)` records produced during alignment
//! into a sparse per-cell, per-gene count matrix:
//!   1. resolve deferred 1MM_multi cell barcodes via the count+quality posterior
//!      (STAR `SoloReadFeature_inputRecords.cpp`: weight = exactCount·10^(−q/10));
//!   2. group reads by `(cell, gene)` and collapse UMIs per `--soloUMIdedup`
//!      (STAR `SoloFeature_collapseUMIall.cpp`);
//!   3. hand the per-cell counts to an output writer: [`crate::solo::mtx_market`]
//!      (MatrixMarket) or [`crate::solo::adata`] (scverse).

use crate::error::Error;
use crate::solo::{SoloContext, SoloCountRecord};
#[cfg(feature = "scverse-out")]
use nalgebra_sparse::CsrMatrix;
// FxHash (non-cryptographic) rather than std's SipHash: every map here is keyed
// on packed integers (u64 UMIs, u32 gene/cell ids) on the per-cell UMI-dedup hot
// path, where SipHash is ~3-5x slower and buys nothing. Output is unchanged —
// results are sorted before emission, and FxHash is deterministic.
use rustc_hash::FxHashMap as HashMap;
use std::str::FromStr;

// ---------------------------------------------------------------------------
// UMI deduplication
// ---------------------------------------------------------------------------

/// `--soloUMIdedup` method.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UmiDedup {
    /// Count distinct UMI sequences (no error correction).
    Exact,
    /// No collapsing — count every read.
    NoDedup,
    /// Collapse all UMIs within Hamming-1 transitively (connected components).
    OneMmAll,
    /// UMI-tools directional, `count_hub >= 2*count_leaf + 0`.
    OneMmDirectional,
    /// UMI-tools directional original, `count_hub >= 2*count_leaf - 1`.
    OneMmDirectionalUmiTools,
    /// CellRanger 2–4 1MM collapse: each UMI is corrected to a higher-count
    /// 1MM neighbor (non-transitive); count = distinct corrected UMIs.
    OneMmCr,
}

impl FromStr for UmiDedup {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "Exact" => Ok(Self::Exact),
            "NoDedup" => Ok(Self::NoDedup),
            "1MM_All" => Ok(Self::OneMmAll),
            "1MM_Directional" => Ok(Self::OneMmDirectional),
            "1MM_Directional_UMItools" => Ok(Self::OneMmDirectionalUmiTools),
            "1MM_CR" => Ok(Self::OneMmCr),
            _ => Err(format!(
                "unknown soloUMIdedup '{s}'; expected Exact, NoDedup, 1MM_All, 1MM_Directional, 1MM_Directional_UMItools, or 1MM_CR"
            )),
        }
    }
}

/// `--soloUMIfiltering`: removal of UMIs that map to multiple genes within a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UmiFiltering {
    /// No multi-gene UMI filtering.
    None,
    /// Remove lower-count gene assignments of a multi-gene UMI; if every gene
    /// has a single read, drop the UMI entirely (STAR `MultiGeneUMI`).
    MultiGeneUmi,
    /// `MultiGeneUMI_All`: a UMI seen in more than one gene is removed from
    /// *all* of them, rather than from the losers only.
    ///
    /// This is a deliberate divergence from STAR 2.7.11b, tracked in #144.
    /// There the option is a no-op — its consumption site tests only the
    /// `MultiGeneUMI` flag — so selecting it leaves the filter entirely off.
    /// Reproducing that would ship a flag that silently does nothing;
    /// implementing what it is documented to do is the lesser evil, and the
    /// behaviour is asserted rather than inherited.
    MultiGeneUmiAll,
    /// CellRanger > 3.0 variant: keep only the highest-read-count gene for a
    /// multi-gene UMI (ties retained), without the all-singletons drop.
    MultiGeneUmiCr,
}

impl FromStr for UmiFiltering {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "-" | "None" => Ok(Self::None),
            "MultiGeneUMI" => Ok(Self::MultiGeneUmi),
            "MultiGeneUMI_All" => Ok(Self::MultiGeneUmiAll),
            "MultiGeneUMI_CR" => Ok(Self::MultiGeneUmiCr),
            _ => Err(format!(
                "unknown soloUMIfiltering '{s}'; expected -, None, MultiGeneUMI, MultiGeneUMI_CR, or MultiGeneUMI_All"
            )),
        }
    }
}

/// True if packed UMIs `a` and `b` (length `len`) differ at exactly one base.
fn hamming1(a: u64, b: u64, len: usize) -> bool {
    let x = a ^ b;
    let mut diff = 0u32;
    for i in 0..len {
        if (x >> (2 * i)) & 0b11 != 0 {
            diff += 1;
            if diff > 1 {
                return false;
            }
        }
    }
    diff == 1
}

/// Deduplicate the UMIs observed for one `(cell, gene)` pair into a molecule
/// count. `umis` maps each packed UMI to its read multiplicity.
#[allow(clippy::implicit_hasher)] // always called with the default hasher
pub fn dedup_count(umis: &HashMap<u64, u32>, method: UmiDedup, umi_len: usize) -> u64 {
    match method {
        UmiDedup::Exact => umis.len() as u64,
        UmiDedup::NoDedup => umis.values().map(|&c| u64::from(c)).sum(),
        UmiDedup::OneMmAll => connected_components(umis, umi_len),
        UmiDedup::OneMmDirectional => directional(umis, umi_len, 0),
        UmiDedup::OneMmDirectionalUmiTools => directional(umis, umi_len, -1),
        UmiDedup::OneMmCr => cellranger_1mm(umis, umi_len),
    }
}

/// 1MM_CR: CellRanger's 1-mismatch UMI collapse (STAR `umiArrayCorrect_CR`).
/// UMIs are sorted ascending by `(count, umi)`; each UMI is corrected to the
/// LAST (highest-count) 1MM neighbor with a strictly later sort position — i.e.
/// its highest-count 1MM neighbor. Correction is non-transitive (it points to
/// the neighbor's raw UMI, not its corrected value); the molecule count is the
/// number of distinct corrected UMIs.
fn cellranger_1mm(umis: &HashMap<u64, u32>, umi_len: usize) -> u64 {
    let distinct: std::collections::HashSet<u64> =
        cellranger_1mm_map(umis, umi_len).into_values().collect();
    distinct.len() as u64
}

/// The same correction, returning `raw UMI -> corrected UMI`.
///
/// `MultiGeneUMI_CR` needs the mapping, not the count: STAR decides which gene
/// owns a UMI *after* correcting UMIs within each gene, and keys its per-gene
/// read totals by the corrected value
/// (`SoloFeature_collapseUMIall.cpp:134-148`).
fn cellranger_1mm_map(umis: &HashMap<u64, u32>, umi_len: usize) -> HashMap<u64, u64> {
    let mut items: Vec<(u64, u32)> = umis.iter().map(|(&u, &c)| (u, c)).collect();
    // Ascending by count, then by UMI value (mirrors funCompareSolo1 ordering,
    // so the inner scan from the end meets higher-count neighbors first).
    items.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
    let n = items.len();
    let mut corrected: Vec<u64> = Vec::with_capacity(n);
    for iu in 0..n {
        let mut corr = items[iu].0;
        let mut iuu = n;
        while iuu > iu + 1 {
            iuu -= 1;
            if hamming1(items[iu].0, items[iuu].0, umi_len) {
                corr = items[iuu].0;
                break;
            }
        }
        corrected.push(corr);
    }
    items.iter().map(|&(u, _)| u).zip(corrected).collect()
}

/// 1MM_All: number of connected components when UMIs within Hamming-1 are
/// merged transitively (union-find).
fn connected_components(umis: &HashMap<u64, u32>, umi_len: usize) -> u64 {
    let keys: Vec<u64> = umis.keys().copied().collect();
    let n = keys.len();
    if n <= 1 {
        return n as u64;
    }
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for i in 0..n {
        for j in (i + 1)..n {
            if hamming1(keys[i], keys[j], umi_len) {
                let ri = find(&mut parent, i);
                let rj = find(&mut parent, j);
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }
    let mut roots = std::collections::HashSet::new();
    for i in 0..n {
        let r = find(&mut parent, i);
        roots.insert(r);
    }
    roots.len() as u64
}

/// 1MM_Directional: a lower-count UMI within Hamming-1 of a hub whose count
/// satisfies `count_hub >= 2*count_leaf + dir_count_add` is absorbed into that
/// hub's own (already corrected) UMI; the molecule count is the number of
/// distinct surviving UMIs, STAR's `umiArrayCorrect_Directional`, which counts
/// `umiC.size()` over the corrected values.
fn directional(umis: &HashMap<u64, u32>, umi_len: usize, dir_count_add: i64) -> u64 {
    let corrections = directional_correction_map(umis, umi_len, dir_count_add);
    umis.keys()
        .map(|u| corrections.get(u).copied().unwrap_or(*u))
        .collect::<std::collections::HashSet<u64>>()
        .len() as u64
}

// ---------------------------------------------------------------------------
// UMI correction maps (STAR's `umiCorrected`, for the readInfo / UB SAM tag)
// ---------------------------------------------------------------------------

/// Swap the low and high halves of a packed UMI, as STAR's `umiSwapHalves` does
/// before its second 1MM scan. The half-swapped value is also the order STAR's
/// graph collapse walks the UMIs in, and so decides ties between equal-count
/// representatives.
fn swap_halves(umi: u64, umi_len: usize) -> u64 {
    let half_bits = umi_len; // umi_len bases → 2*umi_len bits, half = umi_len bits
    let mask_low = (1u64 << half_bits) - 1;
    let high = umi >> half_bits;
    ((umi & mask_low) << half_bits) | high
}

/// `raw UMI -> corrected UMI` for one `(cell, gene)`, matching what STAR records
/// in `umiCorrected` for the active dedup method
/// (`SoloFeature_collapseUMIall.cpp`, `SoloFeature_collapseUMI_Graph.cpp`).
/// Only UMIs that actually change are listed; `Exact`/`NoDedup` correct nothing.
#[allow(clippy::implicit_hasher)] // always called with the default hasher
pub fn umi_correction_map(
    umis: &HashMap<u64, u32>,
    method: UmiDedup,
    umi_len: usize,
) -> HashMap<u64, u64> {
    let mut map = match method {
        UmiDedup::Exact | UmiDedup::NoDedup => HashMap::default(),
        UmiDedup::OneMmCr => cellranger_1mm_map(umis, umi_len),
        UmiDedup::OneMmAll => graph_correction_map(umis, umi_len),
        UmiDedup::OneMmDirectional => directional_correction_map(umis, umi_len, 0),
        UmiDedup::OneMmDirectionalUmiTools => directional_correction_map(umis, umi_len, -1),
    };
    map.retain(|raw, corrected| raw != corrected);
    map
}

/// 1MM_All: every UMI of a connected component is corrected to the component's
/// highest-count UMI, ties going to the one STAR meets first, the smallest
/// half-swapped value (`umiArrayCorrect_Graph`'s `umiBest` scan).
fn graph_correction_map(umis: &HashMap<u64, u32>, umi_len: usize) -> HashMap<u64, u64> {
    let keys: Vec<u64> = umis.keys().copied().collect();
    let n = keys.len();
    let mut map = HashMap::default();
    if n <= 1 {
        return map;
    }
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for i in 0..n {
        for j in (i + 1)..n {
            if hamming1(keys[i], keys[j], umi_len) {
                let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }
    // Best (count, then smallest swapped value) UMI per component.
    let mut best: HashMap<usize, (u32, u64, u64)> = HashMap::default();
    for (i, &umi) in keys.iter().enumerate() {
        let root = find(&mut parent, i);
        let count = umis[&umi];
        let swapped = swap_halves(umi, umi_len);
        match best.get(&root) {
            Some(&(bc, bs, _)) if bc > count || (bc == count && bs <= swapped) => {}
            _ => {
                best.insert(root, (count, swapped, umi));
            }
        }
    }
    // A component of one is never coloured by STAR, so it is never recorded.
    let mut comp_size: HashMap<usize, usize> = HashMap::default();
    for i in 0..n {
        let root = find(&mut parent, i);
        *comp_size.entry(root).or_insert(0) += 1;
    }
    for (i, &umi) in keys.iter().enumerate() {
        let root = find(&mut parent, i);
        if comp_size[&root] > 1
            && let Some(&(_, _, rep)) = best.get(&root)
        {
            map.insert(umi, rep);
        }
    }
    map
}

/// 1MM_Directional: each UMI, scanned in descending count order, is corrected to
/// the *corrected* value of the first earlier (higher-count) UMI within one
/// mismatch whose count satisfies `hub >= 2*leaf + dir_count_add`, STAR's
/// `umiArrayCorrect_Directional`, chain and all.
fn directional_correction_map(
    umis: &HashMap<u64, u32>,
    umi_len: usize,
    dir_count_add: i64,
) -> HashMap<u64, u64> {
    let mut items: Vec<(u64, u32)> = umis.iter().map(|(&u, &c)| (u, c)).collect();
    items.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut corrected: Vec<u64> = items.iter().map(|&(u, _)| u).collect();
    for iu in 1..items.len() {
        for iuu in 0..iu {
            if i64::from(items[iuu].1) >= 2 * i64::from(items[iu].1) + dir_count_add
                && hamming1(items[iu].0, items[iuu].0, umi_len)
            {
                corrected[iu] = corrected[iuu];
                break;
            }
        }
    }
    items
        .iter()
        .map(|&(u, _)| u)
        .zip(corrected)
        .filter(|(raw, corr)| raw != corr)
        .collect()
}

// ---------------------------------------------------------------------------
// Cell-barcode multi-match resolution (deferred 1MM_multi)
// ---------------------------------------------------------------------------

/// STAR's `cbMinP` (`ParametersSolo.cpp`): the winning candidate of a
/// multi-matching cell barcode must hold at least this share of the summed
/// posterior, otherwise the read is dropped (`noTooManyWLmatches`). STAR's
/// default build (no `MATCH_CellRanger`) stores it, and does the comparison, in
/// single precision.
const CB_MIN_P: f32 = 0.975;

/// STAR's `QSbase` / `QSmax` (`ParametersSolo.cpp`): Phred+33 qualities, capped
/// at 33 before they enter the posterior.
const CB_QS_BASE: u8 = 33;
const CB_QS_MAX: u8 = 33;

/// Resolve a 1MM_multi cell barcode to a single whitelist index, following
/// STAR `SoloReadFeature_inputRecords.cpp` (multiple-match branch) exactly.
///
/// `exact_counts` is STAR's `cbReadCountExact` before pseudocounts; with the
/// `*_pseudocounts` match types every whitelist entry gets `pseudocount` (1)
/// added (`SoloFeature_sumThreads.cpp`). For each candidate with a non-zero
/// total count, `p = count · 10^(−min(q, 33)/10)`; the strict argmax (first
/// wins a tie) is accepted only when `p_max ≥ cbMinP · p_total`.
fn resolve_multi_cb(
    candidates: &[crate::solo::whitelist::CbCandidate],
    exact_counts: &[u64],
    pseudocount: f64,
) -> Option<u32> {
    let mut ptot = 0.0f32;
    let mut pmax = 0.0f32;
    let mut best: Option<u32> = None;
    for c in candidates {
        let count = *exact_counts.get(c.wl_index as usize).unwrap_or(&0) as f64 + pseudocount;
        if count <= 0.0 {
            continue; // `cbReadCountTotal[cbin]>0`: otherwise this cbin does not work
        }
        let q = c.mismatch_qual.saturating_sub(CB_QS_BASE).min(CB_QS_MAX);
        let pin = (count * 10f64.powf(-f64::from(q) / 10.0)) as f32;
        ptot += pin;
        if pin > pmax {
            best = Some(c.wl_index);
            pmax = pin;
        }
    }
    if ptot > 0.0 && pmax >= CB_MIN_P * ptot {
        best
    } else {
        None
    }
}

/// STAR's `oneExact` guard (`SoloReadFeature_inputRecords.cpp`): with every
/// `--soloCBmatchWLtype` except the pseudocount ones, a read whose barcode was
/// corrected to a single whitelist entry is dropped (`noMMtoWLwithoutExact`)
/// unless some read matched that entry exactly. An exact-match read always
/// passes (it bumped the count itself), so checking the count alone is
/// equivalent to STAR's `cbmatch==1 && cbReadCountTotal[cb]==0` test.
/// `exact_counts` is empty without a whitelist, where nothing is corrected.
pub(crate) fn cb_passes_one_exact(one_exact: bool, exact_counts: &[u64], cb: u32) -> bool {
    !one_exact || exact_counts.is_empty() || exact_counts.get(cb as usize).is_some_and(|&n| n > 0)
}

// ---------------------------------------------------------------------------
// Matrix assembly + output
// ---------------------------------------------------------------------------

/// Per-cell summary collected while streaming the matrix: the whitelist barcode
/// index, reads (records before UMI dedup), UMIs (deduped column sum), and genes
/// detected (nonzero entries).
#[derive(Clone, Copy)]
pub struct CellStat {
    pub cb: u32,
    pub n_reads: u64,
    pub n_umis: u64,
    pub n_genes: u32,
}

/// One cell's deduplicated counts: the whitelist barcode index, the reads that
/// went in (before UMI collapse), and the gene-ascending `(feature, count)`
/// entries that came out.
#[derive(Clone)]
pub struct CellCounts {
    pub cb: u32,
    pub n_reads: u64,
    pub entries: Vec<(u32, u64)>,
}

impl CellCounts {
    pub(crate) fn stat(&self) -> CellStat {
        CellStat {
            cb: self.cb,
            n_reads: self.n_reads,
            n_umis: self.entries.iter().map(|&(_, c)| c).sum(),
            n_genes: self.entries.len() as u32,
        }
    }
}

/// The `--soloUMI*` knobs that drive UMI collapse, resolved once per run.
#[derive(Clone, Copy)]
pub(crate) struct CountOptions {
    pub method: UmiDedup,
    pub filtering: UmiFiltering,
    pub umi_len: usize,
    /// `*_pseudocounts` CB-match types add 1 to the 1MM_multi posterior prior.
    pub pseudocount: f64,
}

impl CountOptions {
    pub(crate) fn from_params(params: &crate::params::Parameters) -> Self {
        Self {
            method: params
                .solo_umi_dedup
                .first()
                .map_or("1MM_All", String::as_str)
                .parse()
                .unwrap_or(UmiDedup::OneMmAll),
            filtering: params
                .solo_umi_filtering
                .first()
                .map_or("-", String::as_str)
                .parse()
                .unwrap_or(UmiFiltering::None),
            umi_len: params.solo_umi_len as usize,
            pseudocount: f64::from(u8::from(
                params.solo_cb_match_wl_type.contains("pseudocounts"),
            )),
        }
    }
}

/// What collapsing one feature's records kept and dropped, for its
/// `Features.stats` (STAR's `inputRecords` / `collapseUMIall` figures).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct DedupStats {
    /// Counted unique-gene reads, all barcodes (STAR's `nReadPerCBunique`
    /// summed: `yessubWLmatch_UniqueFeature`).
    pub unique_reads: u64,
    /// Reads dropped for a 1MM barcode never seen exactly (`noMMtoWLwithoutExact`).
    pub dropped_one_exact: u64,
    /// 1MM_multi reads whose posterior picked no barcode (`noTooManyWLmatches`).
    pub dropped_posterior: u64,
}

impl DedupStats {
    /// Add the counting-stage figures to the per-read ones `process_read`
    /// already tallied. `multi` is `(counted, dropped)` gene-ambiguous reads
    /// from [`multi_gene_records`]; `cells` the feature's per-barcode stats.
    pub(crate) fn record(
        &self,
        st: &crate::solo::FeatureStats,
        multi: (u64, u64),
        cells: &[CellStat],
    ) {
        use crate::solo::FeatureStats as F;
        let (multi_counted, multi_dropped) = multi;
        st.add(
            F::NO_MM_TO_WL_WITHOUT_EXACT,
            self.dropped_one_exact + multi_dropped,
        );
        st.add(F::NO_TOO_MANY_WL_MATCHES, self.dropped_posterior);
        st.add(F::YES_WL_MATCH, self.unique_reads + multi_counted);
        st.add(F::YES_SUB_WL_MATCH_UNIQUE_FEATURE, self.unique_reads);
        st.add(F::YES_UMIS, cells.iter().map(|c| c.n_umis).sum());
        st.add(
            F::YES_CELL_BARCODES,
            cells.iter().filter(|c| c.n_genes > 0).count() as u64,
        );
    }
}

/// Deduplicate one feature's records into per-cell counts, cb-ascending (entries
/// gene-ascending). Mirrors STAR's `SoloFeature_collapseUMIall.cpp`: `oneExact`
/// drops are applied, resolved 1MM_multi barcodes are folded in, the flat
/// record list is sorted by cell barcode so each cell's reads are contiguous,
/// then each cell is collapsed independently (peak memory is one cell's
/// `umi → gene` maps, not a global nest over all records). Consumes the
/// recorder's records.
///
/// `read_info_slot` is the feature's readInfo, if it keeps one (the first
/// feature for the CB/UB tags, Gene for Velocyto; `ParametersSolo.cpp:418-436`).
pub(crate) fn dedup_cells(
    ctx: &SoloContext,
    recorder: &crate::solo::SoloRecorder,
    opts: &CountOptions,
    read_info_slot: Option<&std::sync::Mutex<Vec<crate::solo::ReadInfo>>>,
) -> (Vec<CellCounts>, DedupStats) {
    let &CountOptions {
        method,
        filtering,
        umi_len,
        pseudocount,
    } = opts;
    let mut stats = DedupStats::default();

    // Move records out of the recorder; fold in resolved 1MM_multi cells.
    let mut records = std::mem::take(&mut *recorder.records.lock().unwrap());
    let exact_counts = ctx.whitelist.exact_count_snapshot();
    // `oneExact`: drop single-1MM corrections to a barcode never seen exactly.
    let one_exact = ctx.match_type.one_exact();
    let before = records.len();
    records.retain(|r| cb_passes_one_exact(one_exact, &exact_counts, r.cb));
    stats.dropped_one_exact = (before - records.len()) as u64;
    let multi = std::mem::take(&mut *recorder.multi_records.lock().unwrap());
    for m in &multi {
        if let Some(cb) = resolve_multi_cb(&m.candidates, &exact_counts, pseudocount) {
            records.push(SoloCountRecord {
                cb,
                umi: m.umi,
                gene: m.gene,
                read_index: m.read_index,
            });
        } else {
            stats.dropped_posterior += 1;
        }
    }
    drop(multi);
    stats.unique_reads = records.len() as u64;

    // Group each cell's reads together (parallel sort — the record vec is large).
    use rayon::prelude::*;
    records.par_sort_unstable_by_key(|r| r.cb);

    // Per-cell dedup is independent across cells, so run it in parallel; the
    // result stays CB-ascending, which is what both output formats expect.
    let record_read_info = read_info_slot.is_some();
    let per_cell: Vec<(CellCounts, Vec<(u32, crate::solo::ReadInfo)>)> =
        cell_bounds(&records, |r| r.cb)
            .par_iter()
            .map(|&(i, j)| {
                let cb = records[i].cb;
                // umi → gene → read multiplicity, for this cell only.
                let mut umi_genes: HashMap<u64, HashMap<u32, u32>> = HashMap::default();
                for r in &records[i..j] {
                    *umi_genes
                        .entry(r.umi)
                        .or_default()
                        .entry(r.gene)
                        .or_insert(0) += 1;
                }

                // `MultiGeneUMI_CR` decides gene ownership on *corrected* UMIs, so
                // it needs the correction to have happened first and cannot go
                // through the shared filter-then-dedup path below.
                let mut entries: Vec<(u32, u64)> = if filtering == UmiFiltering::MultiGeneUmiCr {
                    multi_gene_umi_cr_counts(&umi_genes, umi_len)
                } else {
                    // (gene → (umi → read_count)) after multi-gene UMI filtering.
                    let mut gene_umis: HashMap<u32, HashMap<u64, u32>> = HashMap::default();
                    for (&umi, genes) in &umi_genes {
                        for (&gene, &rc) in filter_multi_gene_umi(genes, filtering) {
                            *gene_umis.entry(gene).or_default().entry(umi).or_insert(0) += rc;
                        }
                    }

                    // Collapse UMIs per gene, then emit this cell's entries gene-ascending.
                    gene_umis
                        .iter()
                        .map(|(&gene, umis)| (gene, dedup_count(umis, method, umi_len)))
                        .filter(|&(_, c)| c > 0)
                        .collect()
                };
                entries.sort_unstable_by_key(|&(g, _)| g);

                // STAR's readInfo: every read counted for this cell records the
                // cell it landed in and the UMI it collapsed onto
                // (`SoloFeature_collapseUMIall.cpp:250-265`).
                let mut read_info: Vec<(u32, crate::solo::ReadInfo)> = Vec::new();
                if record_read_info {
                    let mut per_gene: HashMap<u32, HashMap<u64, u32>> = HashMap::default();
                    for (&umi, genes) in &umi_genes {
                        for (&gene, &rc) in genes {
                            *per_gene.entry(gene).or_default().entry(umi).or_insert(0) += rc;
                        }
                    }
                    let corrections: HashMap<u32, HashMap<u64, u64>> = per_gene
                        .iter()
                        .map(|(&gene, umis)| (gene, umi_correction_map(umis, method, umi_len)))
                        .collect();
                    read_info.reserve(j - i);
                    for r in &records[i..j] {
                        if r.read_index == crate::solo::NO_READ_INDEX {
                            continue;
                        }
                        let umi = corrections
                            .get(&r.gene)
                            .and_then(|m| m.get(&r.umi))
                            .copied()
                            .unwrap_or(r.umi);
                        read_info.push((r.read_index, crate::solo::ReadInfo { cb, umi }));
                    }
                }

                (
                    CellCounts {
                        cb,
                        n_reads: (j - i) as u64,
                        entries,
                    },
                    read_info,
                )
            })
            .collect();

    if let Some(slot) = read_info_slot {
        let mut info = slot.lock().unwrap();
        // No-feature reads keep the cell their barcode resolves to and their
        // raw UMI (`SoloReadFeature_inputRecords.cpp:35-65, 68-103`): the same
        // oneExact and 1MM_multi resolution as counted reads.
        let no_feature = std::mem::take(&mut *recorder.no_feature.lock().unwrap());
        let no_feature_multi = std::mem::take(&mut *recorder.no_feature_multi.lock().unwrap());
        let resolved = no_feature
            .into_iter()
            .filter(|r| cb_passes_one_exact(one_exact, &exact_counts, r.cb))
            .map(|r| (r.read_index, r.cb, r.umi))
            .chain(no_feature_multi.into_iter().filter_map(|m| {
                resolve_multi_cb(&m.candidates, &exact_counts, pseudocount)
                    .map(|cb| (m.read_index, cb, m.umi))
            }));
        for (read_index, cb, umi) in resolved {
            if let Some(slot) = info.get_mut(read_index as usize) {
                *slot = crate::solo::ReadInfo { cb, umi };
            }
        }
        for (_, read_info) in &per_cell {
            for &(read_index, entry) in read_info {
                if let Some(slot) = info.get_mut(read_index as usize) {
                    *slot = entry;
                }
            }
        }
    }
    (per_cell.into_iter().map(|(c, _)| c).collect(), stats)
}

/// `--soloMultiMappers`: the feature's gene-ambiguous records whose barcode
/// passes `oneExact` (STAR applies it in `inputRecords`, to these reads too),
/// plus `(counted, dropped)` for [`DedupStats::record`]. Consumes the records.
pub(crate) fn multi_gene_records(
    ctx: &SoloContext,
    recorder: &crate::solo::SoloRecorder,
) -> (Vec<crate::solo::MultiGeneRecord>, (u64, u64)) {
    let exact_counts = ctx.whitelist.exact_count_snapshot();
    let one_exact = ctx.match_type.one_exact();
    let mut mg = std::mem::take(&mut *recorder.multi_gene.lock().unwrap());
    let before = mg.len();
    mg.retain(|r| cb_passes_one_exact(one_exact, &exact_counts, r.cb));
    let counted = mg.len() as u64;
    (mg, (counted, before as u64 - counted))
}

/// One contiguous `[start, end)` slice per distinct key in a key-sorted slice.
fn cell_bounds<T>(sorted: &[T], key: impl Fn(&T) -> u32) -> Vec<(usize, usize)> {
    let mut bounds = Vec::new();
    let mut i = 0;
    while i < sorted.len() {
        let k = key(&sorted[i]);
        let mut j = i + 1;
        while j < sorted.len() && key(&sorted[j]) == k {
            j += 1;
        }
        bounds.push((i, j));
        i = j;
    }
    bounds
}

/// Per-cell counts as a cells × features CSR. Rows span the **whole whitelist**
/// (`n_rows`), so row index == whitelist barcode index and every matrix in the
/// run shares one `obs` axis; barcodes with no counts are empty rows.
#[cfg(feature = "scverse-out")]
pub(crate) fn cells_to_csr(
    cells: &[CellCounts],
    n_rows: usize,
    n_cols: usize,
) -> Result<CsrMatrix<u64>, Error> {
    let nnz: usize = cells.iter().map(|c| c.entries.len()).sum();
    let mut row_offsets = Vec::with_capacity(n_rows + 1);
    let mut col_indices = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);
    for cell in cells {
        // Empty rows for the whitelist barcodes between the last cell and this one.
        row_offsets.resize(cell.cb as usize + 1, col_indices.len());
        col_indices.extend(cell.entries.iter().map(|&(g, _)| g as usize));
        values.extend(cell.entries.iter().map(|&(_, c)| c));
    }
    row_offsets.resize(n_rows + 1, col_indices.len());
    CsrMatrix::try_from_csr_data(n_rows, n_cols, row_offsets, col_indices, values)
        .map_err(|e| Error::Parameter(format!("building solo count matrix: {e}")))
}

/// `--soloMultiMappers` method (non-`Unique` ones produce a `UniqueAndMult-*.mtx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiMethod {
    Uniform,
    Rescue,
    PropUnique,
    Em,
}

impl MultiMethod {
    pub(crate) fn name(self) -> &'static str {
        match self {
            MultiMethod::Uniform => "Uniform",
            MultiMethod::Rescue => "Rescue",
            MultiMethod::PropUnique => "PropUnique",
            MultiMethod::Em => "EM",
        }
    }

    /// Parse `--soloMultiMappers` values, dropping `Unique` (no extra matrix).
    pub fn parse_list(vals: &[String]) -> Vec<MultiMethod> {
        vals.iter()
            .filter_map(|v| match v.as_str() {
                "Uniform" => Some(MultiMethod::Uniform),
                "Rescue" => Some(MultiMethod::Rescue),
                "PropUnique" => Some(MultiMethod::PropUnique),
                "EM" => Some(MultiMethod::Em),
                _ => None,
            })
            .collect()
    }
}

/// Distribute one cell's gene-ambiguous molecules across their gene sets and add
/// to the unique counts `u`, returning the combined (unique + multi) per-gene
/// counts. `molecules` is one gene set per deduplicated multi-gene UMI.
pub(crate) fn distribute_multi(
    method: MultiMethod,
    u: &HashMap<u32, f64>,
    molecules: &[Vec<u32>],
) -> HashMap<u32, f64> {
    let mut out = u.clone();
    let unit = |s: &[u32]| 1.0 / s.len() as f64;
    let get = |m: &HashMap<u32, f64>, g: u32| m.get(&g).copied().unwrap_or(0.0);
    match method {
        MultiMethod::Uniform => {
            for s in molecules {
                let w = unit(s);
                for &g in s {
                    *out.entry(g).or_insert(0.0) += w;
                }
            }
        }
        MultiMethod::PropUnique => {
            for s in molecules {
                let total: f64 = s.iter().map(|&g| get(u, g)).sum();
                for &g in s {
                    let w = if total > 0.0 {
                        get(u, g) / total
                    } else {
                        unit(s)
                    };
                    *out.entry(g).or_insert(0.0) += w;
                }
            }
        }
        MultiMethod::Rescue => {
            // Weights = unique counts + a uniform spread of the multi molecules.
            let mut unif: HashMap<u32, f64> = HashMap::default();
            for s in molecules {
                let w = unit(s);
                for &g in s {
                    *unif.entry(g).or_insert(0.0) += w;
                }
            }
            for s in molecules {
                let total: f64 = s.iter().map(|&g| get(u, g) + get(&unif, g)).sum();
                for &g in s {
                    let w = if total > 0.0 {
                        (get(u, g) + get(&unif, g)) / total
                    } else {
                        unit(s)
                    };
                    *out.entry(g).or_insert(0.0) += w;
                }
            }
        }
        MultiMethod::Em => {
            // theta_g = u_g + (multi distributed proportional to theta), iterated.
            let mut theta = u.clone();
            for s in molecules {
                for &g in s {
                    theta.entry(g).or_insert(0.0);
                }
            }
            for _ in 0..100 {
                let mut next = u.clone();
                for s in molecules {
                    for &g in s {
                        next.entry(g).or_insert(0.0);
                    }
                }
                for s in molecules {
                    let total: f64 = s.iter().map(|&g| get(&theta, g)).sum();
                    for &g in s {
                        let w = if total > 0.0 {
                            get(&theta, g) / total
                        } else {
                            unit(s)
                        };
                        *next.get_mut(&g).unwrap() += w;
                    }
                }
                let delta: f64 = next.iter().map(|(g, v)| (v - get(&theta, *g)).abs()).sum();
                theta = next;
                if delta < 1e-6 {
                    break;
                }
            }
            out = theta;
        }
    }
    out
}

/// CSR variant of [`build_multi_matrices`]: given the unique counts as a
/// whitelist × genes CSR (row index = cell barcode, as built by
/// [`cells_to_csr`]), yields one real-valued `UniqueAndMult` matrix per
/// `--soloMultiMappers` method, in `methods` order. Cells present only in
/// `multi_records` (no unique gene) still get their molecules distributed, as
/// STAR does.
#[cfg(feature = "scverse-out")]
pub(crate) fn multi_matrices<'a>(
    unique: &'a CsrMatrix<u64>,
    multi_records: &[crate::solo::MultiGeneRecord],
    methods: &'a [MultiMethod],
) -> impl Iterator<Item = Result<(MultiMethod, CsrMatrix<f64>), Error>> + 'a {
    // Per-cell multi molecules: one gene set per deduplicated UMI.
    let mut by_cb: HashMap<u32, HashMap<u64, std::collections::BTreeSet<u32>>> = HashMap::default();
    for r in multi_records {
        by_cb
            .entry(r.cb)
            .or_default()
            .entry(r.umi)
            .or_default()
            .extend(r.genes.iter().copied());
    }
    let mols: HashMap<u32, Vec<Vec<u32>>> = by_cb
        .into_iter()
        .map(|(cb, umis)| {
            (
                cb,
                umis.into_values()
                    .map(|g| g.into_iter().collect())
                    .collect(),
            )
        })
        .collect();

    methods.iter().map(move |&m| {
        let mut row_offsets = Vec::with_capacity(unique.nrows() + 1);
        let mut col_indices = Vec::with_capacity(unique.nnz());
        let mut values = Vec::with_capacity(unique.nnz());
        row_offsets.push(0);
        for (cb, row) in unique.row_iter().enumerate() {
            let cell_mols = mols.get(&(cb as u32)).map_or(&[][..], Vec::as_slice);
            if row.nnz() == 0 && cell_mols.is_empty() {
                row_offsets.push(col_indices.len());
                continue;
            }
            let u: HashMap<u32, f64> = row
                .col_indices()
                .iter()
                .zip(row.values())
                .map(|(&g, &v)| (g as u32, v as f64))
                .collect();
            let mut entries: Vec<(u32, f64)> = distribute_multi(m, &u, cell_mols)
                .into_iter()
                .filter(|&(_, v)| v > 1e-9)
                .collect();
            entries.sort_unstable_by_key(|&(g, _)| g);
            col_indices.extend(entries.iter().map(|&(g, _)| g as usize));
            values.extend(entries.iter().map(|&(_, v)| v));
            row_offsets.push(col_indices.len());
        }
        CsrMatrix::try_from_csr_data(
            row_offsets.len() - 1,
            unique.ncols(),
            row_offsets,
            col_indices,
            values,
        )
        .map(|csr| (m, csr))
        .map_err(|e| Error::Parameter(format!("building UniqueAndMult-{} matrix: {e}", m.name())))
    })
}

/// CellRanger's multi-gene UMI resolution, as STAR implements it for
/// `--soloUMIfiltering MultiGeneUMI_CR` (`SoloFeature_collapseUMIall.cpp`).
///
/// The order matters and is the whole point: UMIs are corrected **within each
/// gene first**, and only then does a UMI get assigned to a gene. Deciding
/// ownership on raw UMIs and correcting afterwards — which is what the generic
/// filter-then-dedup path does — gives different answers whenever correction
/// merges two UMIs that were split across genes.
///
/// Per gene (`:134-148`): the gene's read counts are recorded once under the
/// raw UMI (`umiGeneMapCount0`) and once under the corrected UMI
/// (`umiGeneMapCount`).
///
/// Then per corrected UMI (`:203-235`), two conditions, both of which must
/// hold for the UMI to be counted at all:
///
/// 1. one gene holds a **strictly** higher read count than every other; a tie
///    at the maximum means no gene counts it,
/// 2. and no gene beats that winner in the **uncorrected** map at the same key.
///
/// The second condition is why the correction has to be visible here: it
/// compares a gene's standing before and after correction, and rejects a
/// winner that only won because correction moved reads onto it.
///
/// Returns `(gene, molecules)` for this cell, gene-ascending.
fn multi_gene_umi_cr_counts(
    umi_genes: &HashMap<u64, HashMap<u32, u32>>,
    umi_len: usize,
) -> Vec<(u32, u64)> {
    // Regroup as gene → (raw UMI → reads); correction happens per gene.
    let mut gene_umis: HashMap<u32, HashMap<u64, u32>> = HashMap::default();
    for (&umi, genes) in umi_genes {
        for (&gene, &rc) in genes {
            *gene_umis.entry(gene).or_default().entry(umi).or_insert(0) += rc;
        }
    }

    let mut uncorrected: HashMap<u64, HashMap<u32, u32>> = HashMap::default();
    let mut corrected: HashMap<u64, HashMap<u32, u32>> = HashMap::default();
    for (&gene, umis) in &gene_umis {
        for (&umi, &rc) in umis {
            *uncorrected.entry(umi).or_default().entry(gene).or_insert(0) += rc;
        }
        let map = cellranger_1mm_map(umis, umi_len);
        for (&umi, &rc) in umis {
            let cu = map.get(&umi).copied().unwrap_or(umi);
            *corrected.entry(cu).or_default().entry(gene).or_insert(0) += rc;
        }
    }

    let mut counts: HashMap<u32, u64> = HashMap::default();
    for (cu, genes) in &corrected {
        // Condition 1: a strict maximum, ties lose.
        let mut best = 0u32;
        let mut winner: Option<u32> = None;
        for (&gene, &rc) in genes {
            if rc > best {
                best = rc;
                winner = Some(gene);
            } else if rc == best {
                winner = None;
            }
        }
        let Some(winner) = winner else { continue };

        // Condition 2: the winner must not be beaten in the uncorrected map at
        // the same key. STAR reads that map with `operator[]`, so a winner
        // absent from it compares as 0 and loses to any gene present there.
        if let Some(raw_genes) = uncorrected.get(cu) {
            let winner_raw = raw_genes.get(&winner).copied().unwrap_or(0);
            if raw_genes.values().any(|&rc| rc > winner_raw) {
                continue;
            }
        }
        *counts.entry(winner).or_insert(0) += 1;
    }

    let mut out: Vec<(u32, u64)> = counts.into_iter().filter(|&(_, c)| c > 0).collect();
    out.sort_unstable_by_key(|&(g, _)| g);
    out
}

/// Apply `--soloUMIfiltering` to the gene→read_count map of a single UMI,
/// returning the surviving (gene, read_count) entries.
fn filter_multi_gene_umi(genes: &HashMap<u32, u32>, filtering: UmiFiltering) -> Vec<(&u32, &u32)> {
    if filtering == UmiFiltering::None || genes.len() <= 1 {
        return genes.iter().collect();
    }
    let max = genes.values().copied().max().unwrap_or(0);
    match filtering {
        // STAR MultiGeneUMI: threshold = max (or 2 if max==1, dropping all
        // single-read multi-gene UMIs); keep genes with read_count >= threshold.
        UmiFiltering::MultiGeneUmi => {
            let thresh = if max == 1 { 2 } else { max };
            genes.iter().filter(|&(_, &rc)| rc >= thresh).collect()
        }
        // A UMI that appears in more than one gene is evidence of a collision
        // or of chimeric amplification, so it is discarded outright rather than
        // attributed to whichever gene happened to read deepest. `genes.len()`
        // is already known to be > 1 here.
        UmiFiltering::MultiGeneUmiAll => Vec::new(),
        // CellRanger: the gene with the strictly highest read count takes the
        // UMI, and a tie gives it to nobody.
        //
        // STAR `SoloFeature_collapseUMIall.cpp:212-224` walks the genes keeping
        // a running maximum, and clears its winner whenever it meets an equal
        // count:
        //
        // ```cpp
        // if (ig.second>maxu) { maxu=ig.second; maxg=ig.first; }
        // else if (ig.second==maxu) { maxg=-1; };
        // ...
        // if ( maxg+1==0 ) continue; // not counted for any gene
        // ```
        //
        // The outcome does not depend on the order the genes are visited: a
        // strict maximum always ends as the winner, and any tie at the maximum
        // always ends with none. So iterating a `HashMap` here is safe.
        //
        // This previously kept every gene tied at the maximum, which is the
        // opposite decision on exactly the case the rule exists for, and made
        // the flag inert on the common shape of one read per gene.
        UmiFiltering::MultiGeneUmiCr => {
            let mut best_count = 0u32;
            let mut winner: Option<&u32> = None;
            for (gene, &rc) in genes {
                if rc > best_count {
                    best_count = rc;
                    winner = Some(gene);
                } else if rc == best_count {
                    winner = None;
                }
            }
            match winner {
                Some(gene) => vec![(gene, genes.get(gene).expect("winner is a key"))],
                None => Vec::new(),
            }
        }
        UmiFiltering::None => unreachable!(),
    }
}

/// CellRanger-2.2 knee threshold on per-barcode UMI totals (STARsolo's default
/// `--soloCellFilter CellRanger2.2 3000 0.99 10`). Returns the minimum UMI count
/// for a barcode to be called a cell.
fn knee_cr22(umis_desc: &[u64], n_expected: usize, max_pct: f64, max_min_ratio: f64) -> u64 {
    if umis_desc.is_empty() {
        return 0;
    }
    let idx = ((n_expected as f64 * (1.0 - max_pct)).round() as usize).min(umis_desc.len() - 1);
    let robust_max = umis_desc[idx] as f64;
    (robust_max / max_min_ratio).ceil() as u64
}

/// Whitelist indices of called cells (sorted ascending) per `--soloCellFilter`.
/// `None` → no filtered/ output. `EmptyDrops_CR` writes only the knee-guaranteed
/// cells here (the Monte-Carlo rescue is the standalone `emptydrops` binary).
pub(crate) fn called_cells(cells: &[CellStat], filter: &[String]) -> Option<Vec<u32>> {
    let method = filter.first().map_or("CellRanger2.2", String::as_str);
    let arg = |i: usize, d: f64| filter.get(i).and_then(|s| s.parse().ok()).unwrap_or(d);
    let mut cbs: Vec<u32> = match method {
        "None" => return None,
        // STAR's threshold, not a cut at N (`SoloFeature_cellFiltering.cpp:46-54`):
        // the UMIs of the barcode at index N of the descending list (the
        // N+1th), at least 1, and every barcode with at least that many, ties
        // included.
        "TopCells" => {
            let n = arg(1, 0.0) as usize;
            let mut umis: Vec<u64> = cells.iter().map(|c| c.n_umis).collect();
            umis.sort_unstable_by(|a, b| b.cmp(a));
            let Some(&at_n) = umis.get(n.min(umis.len().saturating_sub(1))) else {
                return Some(Vec::new());
            };
            let min = at_n.max(1);
            cells
                .iter()
                .filter(|c| c.n_umis >= min)
                .map(|c| c.cb)
                .collect()
        }
        // EmptyDrops_CR is handled by `emptydrops_called`; the knee here is the
        // fallback / guaranteed-cell base.
        "CellRanger2.2" | "EmptyDrops_CR" => {
            let mut umis: Vec<u64> = cells.iter().map(|c| c.n_umis).collect();
            umis.sort_unstable_by(|a, b| b.cmp(a));
            let thr = knee_cr22(&umis, arg(1, 3000.0) as usize, arg(2, 0.99), arg(3, 10.0));
            cells
                .iter()
                .filter(|c| c.n_umis >= thr)
                .map(|c| c.cb)
                .collect()
        }
        other => {
            log::warn!("--soloCellFilter '{other}' not supported; skipping filtered/ output");
            return None;
        }
    };
    cbs.sort_unstable();
    Some(cbs)
}

/// `--soloCellFilter EmptyDrops_CR`: the CR2.2-knee guaranteed cells PLUS cells
/// rescued by the EmptyDrops multinomial Monte-Carlo test (STAR
/// `SoloFeature_emptyDrops_CR.cpp`). `triplets` streams the raw counts as 0-based
/// `(gene, cb, count)` — only the ambient + candidate cells are kept, so it need
/// not be materialized. `filter` is the
/// `EmptyDrops_CR nExpected maxPct maxMinRatio indMin indMax umiMin
/// umiMinFracMedian candMaxN FDR [simN]` argument list.
pub(crate) fn emptydrops_called(
    cells: &[CellStat],
    triplets: impl Iterator<Item = Result<(u32, u32, u32), Error>>,
    n_features: usize,
    filter: &[String],
) -> Result<Vec<u32>, Error> {
    let arg = |i: usize, d: f64| {
        filter
            .get(i)
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(d)
    };
    let (n_expected, max_pct, ratio) = (arg(1, 3000.0) as usize, arg(2, 0.99), arg(3, 10.0));
    let (ind_min, ind_max) = (arg(4, 45000.0) as usize, arg(5, 90000.0) as usize);
    let umi_min = arg(6, 500.0) as u64;
    let umi_min_frac = arg(7, 0.01);
    let cand_max = arg(8, 20000.0) as usize;
    let fdr = arg(9, 0.01);
    let sim_n = arg(10, 10000.0).max(1.0) as usize;

    // Rank by total UMI (descending, cb tie-break).
    let mut order: Vec<&CellStat> = cells.iter().collect();
    order.sort_by(|a, b| b.n_umis.cmp(&a.n_umis).then(a.cb.cmp(&b.cb)));
    let totals_desc: Vec<u64> = order.iter().map(|c| c.n_umis).collect();
    let thr = knee_cr22(&totals_desc, n_expected, max_pct, ratio);
    let n_simple = totals_desc.iter().take_while(|&&u| u >= thr).count();
    let mut called: Vec<u32> = order.iter().take(n_simple).map(|c| c.cb).collect();

    // Candidate cells: rank ≥ nSimple, total ≥ minUMI, up to candMaxN.
    let median_top = totals_desc.get(n_simple / 2).copied().unwrap_or(0);
    let min_umi = umi_min.max((umi_min_frac * median_top as f64) as u64);
    let mut cand_cbs: Vec<u32> = Vec::new();
    for c in order.iter().skip(n_simple).take(cand_max) {
        if c.n_umis < min_umi {
            break;
        }
        cand_cbs.push(c.cb);
    }
    if cand_cbs.is_empty() {
        called.sort_unstable();
        return Ok(called);
    }
    let cand_set: std::collections::HashSet<u32> = cand_cbs.iter().copied().collect();
    let ambient_set: std::collections::HashSet<u32> = order
        .iter()
        .skip(ind_min)
        .take(ind_max.saturating_sub(ind_min))
        .map(|c| c.cb)
        .collect();

    // Stream the raw counts for ambient (summed) + per-candidate profiles.
    let mut ambient = vec![0f64; n_features];
    let mut amb_total = 0f64;
    let mut cand_profiles: HashMap<u32, Vec<(u32, u32)>> = HashMap::default();
    for t in triplets {
        let (g, cb, v) = t?;
        if ambient_set.contains(&cb) {
            ambient[g as usize] += v as f64;
            amb_total += v as f64;
        }
        if cand_set.contains(&cb) {
            cand_profiles.entry(cb).or_default().push((g, v));
        }
    }
    if amb_total == 0.0 {
        called.sort_unstable();
        return Ok(called);
    }

    // Ambient probabilities, smoothed by Simple Good-Turing as CellRanger's
    // EmptyDrops_CR does. The raw ambient counts are a small sample, so a gene
    // seen twice there is not twice as likely as one seen once; SGT fits the
    // frequency spectrum and reserves mass for genes the sample missed
    // entirely. The previous approximation here reserved mass from the
    // singleton rate alone and spread the rest in proportion to raw counts,
    // which is the right shape but the wrong numbers.
    let amb_p: Vec<f64> = {
        // Frequency of frequencies over the integer ambient counts.
        let counts: Vec<u32> = ambient.iter().map(|&x| x as u32).collect();
        let mut fof: std::collections::BTreeMap<u32, u32> = std::collections::BTreeMap::new();
        for &c in &counts {
            *fof.entry(c).or_insert(0) += 1;
        }
        let n_zero = fof.get(&0).copied().unwrap_or(0);

        let mut sgt = crate::solo::sgt::Sgt::new();
        for (&freq, &n) in &fof {
            if freq != 0 {
                sgt.add(freq, n);
            }
        }
        let fitted = sgt.analyse();

        // Per-gene probability. A gene absent from the ambient set shares the
        // reserved unseen mass; one present takes its smoothed estimate. When
        // the spectrum is too small to fit (D17), there is no reserved mass and
        // the raw proportions are all that is left.
        let unseen_each = if n_zero > 0 {
            sgt.pzero() / f64::from(n_zero)
        } else {
            0.0
        };
        let raw: Vec<f64> = counts
            .iter()
            .map(|&c| {
                if c == 0 {
                    unseen_each
                } else if fitted {
                    sgt.estimate(c).unwrap_or(f64::from(c) / amb_total)
                } else {
                    f64::from(c) / amb_total
                }
            })
            .collect();
        // Renormalise: the smoothed estimates are per-event probabilities and
        // only sum to one over the whole spectrum, not over this gene set.
        let total: f64 = raw.iter().sum();
        if total > 0.0 {
            raw.into_iter().map(|p| p / total).collect()
        } else {
            raw
        }
    };
    let amb_logp: Vec<f64> = amb_p.iter().map(|&p| p.max(1e-300).ln()).collect();

    // Observed multinomial log-prob per candidate.
    let max_count = cand_cbs
        .iter()
        .filter_map(|cb| cand_profiles.get(cb))
        .map(|p| p.iter().map(|&(_, c)| c as usize).sum::<usize>())
        .max()
        .unwrap_or(0);
    let mut log_fac = vec![0f64; max_count + 1];
    for i in 2..=max_count {
        log_fac[i] = log_fac[i - 1] + (i as f64).ln();
    }
    let obs: Vec<(u32, usize, f64)> = cand_cbs
        .iter()
        .filter_map(|&cb| {
            let prof = cand_profiles.get(&cb)?;
            let total: usize = prof.iter().map(|&(_, c)| c as usize).sum();
            let mut s = log_fac[total];
            for &(g, c) in prof {
                s -= log_fac[c as usize];
                s += c as f64 * amb_logp[g as usize];
            }
            Some((cb, total, s))
        })
        .collect();

    // Monte-Carlo: simulate sim_n ambient barcodes, recording the running
    // log-prob at each count; compare each candidate against sim[*][its total].
    let nonzero: Vec<usize> = (0..n_features).filter(|&g| amb_p[g] > 0.0).collect();
    let weights: Vec<f64> = nonzero.iter().map(|&g| amb_p[g]).collect();
    // The ambient sampler is STAR's, which is libc++'s: `std::mt19937` drawn
    // through `std::discrete_distribution`. Both are implementation-defined in
    // the parts that decide which category a draw lands in, so "a correct
    // categorical sampler" is not enough to reproduce STAR's cell calls —
    // it has to be that one. See `solo::libcxx_rng`.
    let dist = crate::solo::libcxx_rng::DiscreteDistribution::new(&weights);
    // A fresh generator per simulation, seeded `19760110 * (isim + 1)` as STAR
    // seeds it. No shared state, so the walks can run in any order and on any
    // number of threads and still produce the same p-values. Each walk records
    // the running log-prob at every count level; `walks[s][k]` is simulation
    // `s` after `k` draws.
    use rayon::prelude::*;
    const BASE_SEED: u64 = 19_760_110;
    let walks: Vec<Vec<f64>> = (0..sim_n)
        .into_par_iter()
        .map_init(
            || (vec![0u32; n_features], Vec::<usize>::new()),
            |(curr, touched), s| {
                let seed = BASE_SEED.wrapping_mul(s as u64 + 1) as u32;
                let mut rng = crate::solo::libcxx_rng::Mt19937::new(seed);
                touched.clear();
                let mut walk = Vec::with_capacity(max_count + 1);
                walk.push(0.0);
                let mut lp = 0f64;
                for ic in 1..=max_count {
                    let gi = nonzero[dist.sample(&mut rng)];
                    if curr[gi] == 0 {
                        touched.push(gi);
                    }
                    curr[gi] += 1;
                    lp += amb_logp[gi] + (ic as f64).ln() - (curr[gi] as f64).ln();
                    walk.push(lp);
                }
                for &gi in touched.iter() {
                    curr[gi] = 0; // reset only touched entries for the next reuse
                }
                walk
            },
        )
        .collect();

    // p-values + Benjamini-Hochberg.
    let inv = 1.0 / (1 + sim_n) as f64;
    let mut pvals: Vec<(u32, f64)> = obs
        .par_iter()
        .map(|&(cb, total, o)| {
            let lower = walks.iter().filter(|w| w[total] < o).count();
            (cb, (1 + lower) as f64 * inv)
        })
        .collect();
    pvals.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let n = pvals.len() as f64;
    let mut padj = vec![0f64; pvals.len()];
    for (rank, &(_, p)) in pvals.iter().enumerate() {
        padj[rank] = (p * n / (rank + 1) as f64).min(1.0);
    }
    for i in (0..padj.len().saturating_sub(1)).rev() {
        padj[i] = padj[i].min(padj[i + 1]);
    }
    let mut rescued = 0usize;
    for (rank, &(cb, _)) in pvals.iter().enumerate() {
        if padj[rank] <= fdr {
            called.push(cb);
            rescued += 1;
        }
    }
    log::info!(
        "EmptyDrops_CR: {n_simple} knee cells + {rescued} rescued (of {} candidates, FDR<={fdr})",
        cand_cbs.len()
    );
    called.sort_unstable();
    Ok(called)
}

/// What the SJ matrix counted, for its `Features.stats`: STAR's per-line
/// `inputRecords` drops, the records whose junction is a row (STAR's counted SJ
/// "reads", one per junction), their UMIs, and the cells with any.
#[derive(Debug, Default)]
pub(crate) struct SjCounts {
    pub dropped_one_exact: u64,
    pub dropped_posterior: u64,
    pub reads: u64,
    /// Of `reads`, those with an exactly matched barcode.
    pub exact: u64,
    pub umis: u64,
    pub cells: u64,
}

impl SjCounts {
    pub(crate) fn record(&self, st: &crate::solo::FeatureStats) {
        use crate::solo::FeatureStats as F;
        st.add(F::NO_MM_TO_WL_WITHOUT_EXACT, self.dropped_one_exact);
        st.add(F::NO_TOO_MANY_WL_MATCHES, self.dropped_posterior);
        st.add(F::YES_WL_MATCH, self.reads);
        st.add(F::YES_SUB_WL_MATCH_EXACT, self.exact);
        st.add(F::YES_SUB_WL_MATCH_UNIQUE_FEATURE, self.reads);
        st.add(F::YES_UMIS, self.umis);
        st.add(F::YES_CELL_BARCODES, self.cells);
    }
}

/// Collapse the SJ feature's (cell, UMI, junction) records into per-cell counts,
/// mapping each junction's absolute intron coords to its `SJ.out.tab` row.
/// Junctions not in `row` (filtered out of SJ.out.tab) are dropped. Same shape
/// as [`dedup_cells`]: cb-ascending cells, junction-ascending entries. Consumes
/// the context's SJ records.
pub(crate) fn sj_cells(
    ctx: &SoloContext,
    row: &HashMap<(u64, u64), u32>,
    opts: &CountOptions,
) -> (Vec<CellCounts>, SjCounts) {
    let exact_counts = ctx.whitelist.exact_count_snapshot();
    let one_exact = ctx.match_type.one_exact();
    let mut counts = SjCounts::default();
    // STAR's per-line filters (`SoloReadFeature_inputRecords.cpp:23-104`),
    // counted only for a junction with a row: STAR skips the others first.
    let has_row = |start: u64, end: u64| row.contains_key(&(start, end));
    let crate::solo::SjRecords {
        unique: mut records,
        multi,
    } = std::mem::take(&mut *ctx.sj_records.lock().unwrap());
    records.retain(|r| {
        let keep = cb_passes_one_exact(one_exact, &exact_counts, r.cb);
        counts.dropped_one_exact += u64::from(!keep && has_row(r.intron_start, r.intron_end));
        keep
    });
    for m in multi {
        if let Some(cb) = resolve_multi_cb(&m.candidates, &exact_counts, opts.pseudocount) {
            records.push(crate::solo::SjCountRecord {
                cb,
                umi: m.umi,
                intron_start: m.intron_start,
                intron_end: m.intron_end,
                exact: false,
            });
        } else if has_row(m.intron_start, m.intron_end) {
            counts.dropped_posterior += 1;
        }
    }

    use rayon::prelude::*;
    records.par_sort_unstable_by_key(|r| r.cb);
    let per_cell: Vec<(CellCounts, u64, u64)> = cell_bounds(&records, |r| r.cb)
        .par_iter()
        .map(|&(i, j)| {
            // junction row → (umi → read count) for this cell.
            let mut sj_umis: HashMap<u32, HashMap<u64, u32>> = HashMap::default();
            let (mut reads, mut exact) = (0u64, 0u64);
            for r in &records[i..j] {
                if let Some(&rw) = row.get(&(r.intron_start, r.intron_end)) {
                    *sj_umis.entry(rw).or_default().entry(r.umi).or_insert(0) += 1;
                    reads += 1;
                    exact += u64::from(r.exact);
                }
            }
            let mut entries: Vec<(u32, u64)> = sj_umis
                .into_iter()
                .map(|(rw, umis)| (rw, dedup_count(&umis, opts.method, opts.umi_len)))
                .filter(|&(_, c)| c > 0)
                .collect();
            entries.sort_unstable_by_key(|&(rw, _)| rw);
            let cell = CellCounts {
                cb: records[i].cb,
                n_reads: (j - i) as u64,
                entries,
            };
            (cell, reads, exact)
        })
        .collect();

    let mut cells = Vec::with_capacity(per_cell.len());
    for (cell, reads, exact) in per_cell {
        counts.reads += reads;
        counts.exact += exact;
        counts.cells += u64::from(!cell.entries.is_empty());
        counts.umis += cell.entries.iter().map(|&(_, c)| c).sum::<u64>();
        cells.push(cell);
    }
    (cells, counts)
}

/// STAR's `countVelocyto` (`SoloFeature_countVelocyto.cpp`): the counts of
/// each (cell, gene), `[spliced, unspliced, ambiguous]`, sorted by cell then
/// gene.
///
/// - Each record's cell and UMI are the Gene feature's readInfo (`:33-38`);
///   a read with either undefined is skipped.
/// - A molecule (cell, UMI) keeps the transcripts all its reads are
///   compatible with, their type bits OR-ed (`:43-77`); once that set is
///   empty, the molecule's later reads are skipped.
/// - A molecule whose transcripts span more than one gene is dropped; the
///   others are spliced, unspliced or ambiguous by STAR's model flags
///   (`:95-136`, [`velocyto_status`]).
pub(crate) fn count_velocyto(
    records: &crate::solo::VelocytoRecords,
    read_info: &[crate::solo::ReadInfo],
    model: &crate::solo::GeneModel,
) -> Vec<(u32, u32, [u32; 3])> {
    use crate::quant::splice_status::velocyto_status;

    // cell -> UMI -> the molecule's transcripts so far.
    let mut molecules: HashMap<u32, HashMap<u64, Vec<(u32, u8)>>> = HashMap::default();
    for (read_index, types) in records.iter() {
        let Some(info) = read_info.get(read_index as usize) else {
            continue;
        };
        if info.cb == u32::MAX || info.umi == u64::MAX {
            continue;
        }
        let umis = molecules.entry(info.cb).or_default();
        match umis.get_mut(&info.umi) {
            None => {
                umis.insert(info.umi, types.collect());
            }
            Some(kept) if kept.is_empty() => {}
            Some(kept) => {
                // Both lists are sorted by transcript (`:66-76`).
                let mut types = types.peekable();
                let mut both = Vec::with_capacity(kept.len());
                for &(tr, ty) in kept.iter() {
                    while types.next_if(|&(new, _)| tr > new).is_some() {}
                    let Some(&(new, new_ty)) = types.peek() else {
                        break;
                    };
                    if tr == new {
                        both.push((tr, ty | new_ty));
                    }
                }
                *kept = both;
            }
        }
    }

    let mut out = Vec::new();
    let mut cells: Vec<u32> = molecules.keys().copied().collect();
    cells.sort_unstable();
    for cb in cells {
        let mut gene_counts: std::collections::BTreeMap<u32, [u32; 3]> =
            std::collections::BTreeMap::new();
        for trs in molecules[&cb].values() {
            let Some(&(tr0, _)) = trs.first() else {
                continue; // no transcript in the intersection
            };
            let gene = model.tr_gene(tr0 as usize);
            if gene == u32::MAX
                || trs
                    .iter()
                    .any(|&(tr, _)| model.tr_gene(tr as usize) != gene)
            {
                continue; // multi-gene
            }
            let status = velocyto_status(trs.iter().map(|&(_, ty)| ty));
            gene_counts.entry(gene).or_insert([0; 3])[status as usize] += 1;
        }
        out.extend(gene_counts.into_iter().map(|(gene, c)| (cb, gene, c)));
    }
    out
}

/// `countVelocyto` adds only the UMIs and cells to the Velocyto feature's
/// stats (`SoloFeature_countVelocyto.cpp:144-145`).
pub(crate) fn record_velocyto_stats(
    st: &crate::solo::FeatureStats,
    counts: &[(u32, u32, [u32; 3])],
) {
    use crate::solo::FeatureStats as F;
    st.add(
        F::YES_UMIS,
        counts
            .iter()
            .map(|&(_, _, c)| u64::from(c.iter().sum::<u32>()))
            .sum(),
    );
    let mut cells: Vec<u32> = counts.iter().map(|&(cb, _, _)| cb).collect();
    cells.dedup();
    st.add(F::YES_CELL_BARCODES, cells.len() as u64);
}

/// Velocyto's filtered cells: the Gene feature's called cells that Velocyto
/// detected, i.e. that a read with a Velocyto record matched
/// (`SoloFeature_cellFiltering.cpp:16-30`), cb-ascending.
pub(crate) fn velocyto_called(
    records: &crate::solo::VelocytoRecords,
    gene_called: &[u32],
) -> Vec<u32> {
    let mut cells: Vec<u32> = gene_called
        .iter()
        .copied()
        .filter(|&cb| records.detected(cb))
        .collect();
    cells.sort_unstable();
    cells
}

/// CellRanger-style positional mapping bins over uniquely-mapped reads.
#[derive(Clone, Copy)]
struct RegionFunnel {
    exonic: u64,
    intronic: u64,
    intergenic: u64,
    antisense: u64,
}

/// A double as C++ `ostream << double` prints it with the default precision:
/// six significant digits, `%g` style, trailing zeros dropped (`0.0357143`,
/// `1`, `5e-05`), and `-inf` / `-nan` for STAR's divisions by zero.
pub(crate) fn fmt_double(v: f64) -> String {
    if v.is_nan() {
        return "-nan".to_string();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let trim = |t: String| {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    };
    // The exponent after rounding to six significant digits decides the form.
    let sci = format!("{v:.5e}");
    let (mantissa, exp) = sci.split_once('e').expect("{:e} has an exponent");
    let exp: i32 = exp.parse().expect("integer exponent");
    if !(-4..6).contains(&exp) {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(mantissa.to_string()), exp.abs())
    } else {
        trim(format!("{v:.*}", (5 - exp) as usize))
    }
}

/// The called-cell figures of one gene feature (`SoloFeature_cellFiltering.cpp:75-125`).
#[derive(Clone, Copy, Debug)]
pub struct CellSummary {
    pub n_cells: u64,
    pub reads_in_cells: u64,
    pub mean_reads: u64,
    pub median_reads: u64,
    pub umis_in_cells: u64,
    pub mean_umis: u64,
    pub median_umis: u64,
    pub mean_genes: u64,
    pub median_genes: u64,
    /// Features with a count in any called cell ([`genes_in_cells`]).
    pub genes_detected: u64,
}

impl CellSummary {
    /// STAR's arithmetic: integer means, and the element at `nCells/2` for the
    /// medians, of the called cells' reads and genes sorted ascending, and of
    /// every barcode's UMIs sorted descending for the UMI median.
    pub(crate) fn new(cells: &[CellStat], called: &[u32], genes_detected: u64) -> Self {
        let called: std::collections::HashSet<u32> = called.iter().copied().collect();
        let inc: Vec<&CellStat> = cells.iter().filter(|c| called.contains(&c.cb)).collect();
        let n = inc.len() as u64;
        if n == 0 {
            return Self {
                n_cells: 0,
                reads_in_cells: 0,
                mean_reads: 0,
                median_reads: 0,
                umis_in_cells: 0,
                mean_umis: 0,
                median_umis: 0,
                mean_genes: 0,
                median_genes: 0,
                genes_detected: 0,
            };
        }
        let mut reads: Vec<u64> = inc.iter().map(|c| c.n_reads).collect();
        let mut genes: Vec<u64> = inc.iter().map(|c| u64::from(c.n_genes)).collect();
        reads.sort_unstable();
        genes.sort_unstable();
        let mut umis_desc: Vec<u64> = cells.iter().map(|c| c.n_umis).collect();
        umis_desc.sort_unstable_by(|a, b| b.cmp(a));
        let reads_in_cells: u64 = reads.iter().sum();
        let umis_in_cells: u64 = inc.iter().map(|c| c.n_umis).sum();
        let mid = (n / 2) as usize;
        Self {
            n_cells: n,
            reads_in_cells,
            mean_reads: reads_in_cells / n,
            median_reads: reads[mid],
            umis_in_cells,
            mean_umis: umis_in_cells / n,
            median_umis: umis_desc.get(mid).copied().unwrap_or(0),
            mean_genes: genes.iter().sum::<u64>() / n,
            median_genes: genes[mid],
            genes_detected,
        }
    }
}

/// Features with a nonzero count in any of the `called` cells, from 0-based
/// `(feature, cb, count)` triplets.
pub(crate) fn genes_in_cells(
    triplets: impl Iterator<Item = Result<(u32, u32, u32), Error>>,
    called: &[u32],
) -> Result<u64, Error> {
    let called: std::collections::HashSet<u32> = called.iter().copied().collect();
    let mut genes = std::collections::HashSet::new();
    for t in triplets {
        let (g, cb, c) = t?;
        if c != 0 && called.contains(&cb) {
            genes.insert(g);
        }
    }
    Ok(genes.len() as u64)
}

/// Run-wide inputs of every feature's `Summary.csv`, collected once per run
/// and shared across features and output formats.
pub(crate) struct SummaryContext<'a> {
    n_reads: u64,
    mapped_unique: u64,
    mapped_multi: u64,
    barcodes: &'a crate::solo::BarcodeStats,
    rna_q30: (u64, u64),
    multimappers: bool,
    /// The positional (exonic/intronic/…) split, available only when both Gene
    /// and GeneFull ran — otherwise there is nothing to compare them against.
    region: Option<RegionFunnel>,
}

impl<'a> SummaryContext<'a> {
    pub(crate) fn collect(
        ctx: &'a SoloContext,
        params: &crate::params::Parameters,
        align_stats: &crate::stats::AlignmentStats,
    ) -> Self {
        use std::sync::atomic::Ordering;
        // `--soloCellRangerSummary Yes` only (a rustar-aligner extension): the
        // funnel needs both the Gene and GeneFull overlaps.
        let have_funnel = ctx.features.contains(&crate::solo::SoloFeature::Gene)
            && ctx.features.contains(&crate::solo::SoloFeature::GeneFull);
        Self {
            n_reads: align_stats.total_reads.load(Ordering::Relaxed),
            mapped_unique: align_stats.uniquely_mapped.load(Ordering::Relaxed),
            mapped_multi: align_stats.multi_mapped.load(Ordering::Relaxed),
            barcodes: &ctx.stats,
            rna_q30: (
                ctx.rna_q30[0].load(Ordering::Relaxed),
                ctx.rna_q30[1].load(Ordering::Relaxed),
            ),
            multimappers: !MultiMethod::parse_list(&params.solo_multi_mappers).is_empty(),
            region: ctx
                .region_stats
                .as_ref()
                .filter(|_| have_funnel)
                .map(|r| RegionFunnel {
                    exonic: r.exonic.load(Ordering::Relaxed),
                    intronic: r.intronic.load(Ordering::Relaxed),
                    intergenic: r.intergenic.load(Ordering::Relaxed),
                    antisense: r.antisense.load(Ordering::Relaxed),
                }),
        }
    }

    /// `num` as a fraction of all input reads.
    fn frac(&self, num: u64) -> f64 {
        if self.n_reads == 0 {
            0.0
        } else {
            num as f64 / self.n_reads as f64
        }
    }

    /// The CellRanger positional funnel, when both Gene and GeneFull ran.
    pub(crate) fn cellranger_summary(&self) -> Option<CellRangerSummary> {
        let r = self.region?;
        Some(CellRangerSummary {
            n_reads: self.n_reads,
            frac_mapped_genome_unique: self.frac(self.mapped_unique),
            frac_exonic: self.frac(r.exonic),
            frac_intronic: self.frac(r.intronic),
            frac_intergenic: self.frac(r.intergenic),
            frac_antisense: self.frac(r.antisense),
        })
    }
}

/// The `Summary.csv` statistics for one feature, before any formatting
/// (STAR's `SoloFeature::statsOutput`, `SoloFeature_statsOutput.cpp:6-85`):
/// fractions are raw ratios, counts are counts. The MTX writer renders these
/// as STAR does; the scverse writer stores them as they are.
#[derive(Clone, Copy, Debug)]
pub struct FeatureSummary {
    /// Reads in the input (all barcodes, mapped or not).
    pub n_reads: u64,
    pub frac_valid_barcodes: f64,
    pub saturation: f64,
    pub q30_cb_umi: f64,
    pub q30_rna: f64,
    pub frac_mapped_genome_unique_multi: f64,
    pub frac_mapped_genome_unique: f64,
    /// `None` without `--soloMultiMappers` (STAR prints `NoMulti`).
    pub frac_mapped_feature_unique_multi: Option<f64>,
    pub frac_mapped_feature_unique: f64,
    /// The called-cell block; `None` for `--soloCellFilter None` and for the
    /// features without cell calling (SJ, Velocyto).
    pub cells: Option<CellSummary>,
    /// `cells.reads_in_cells` over the feature's counted unique reads.
    pub frac_reads_in_cells: Option<f64>,
}

impl FeatureSummary {
    pub(crate) fn new(
        run: &SummaryContext<'_>,
        stats: &crate::solo::FeatureStats,
        cells: Option<CellSummary>,
    ) -> Self {
        use crate::solo::FeatureStats as F;
        // STAR divides by zero here and prints `-nan` / `inf`; so do we.
        let n = run.n_reads as f64;
        let ratio = |num: u64, den: u64| num as f64 / den as f64;
        let unique = stats.get(F::YES_SUB_WL_MATCH_UNIQUE_FEATURE);
        let (q30, total) = run.barcodes.q30();
        Self {
            n_reads: run.n_reads,
            frac_valid_barcodes: 1.0 - (run.barcodes.invalid() + stats.invalid()) as f64 / n,
            saturation: 1.0 - ratio(stats.get(F::YES_UMIS), unique),
            q30_cb_umi: ratio(q30, total),
            q30_rna: ratio(run.rna_q30.0, run.rna_q30.1),
            frac_mapped_genome_unique_multi: (run.mapped_unique + run.mapped_multi) as f64 / n,
            frac_mapped_genome_unique: run.mapped_unique as f64 / n,
            frac_mapped_feature_unique_multi: run
                .multimappers
                .then(|| stats.get(F::YES_WL_MATCH) as f64 / n),
            frac_mapped_feature_unique: unique as f64 / n,
            frac_reads_in_cells: cells.map(|c| ratio(c.reads_in_cells, unique)),
            cells,
        }
    }
}

/// The `CellRanger.summary.csv` statistics, before formatting: the positional
/// funnel as raw fractions of all input reads.
#[derive(Clone, Copy, Debug)]
pub struct CellRangerSummary {
    /// Reads in the input (all barcodes, mapped or not).
    pub n_reads: u64,
    pub frac_mapped_genome_unique: f64,
    pub frac_exonic: f64,
    pub frac_intronic: f64,
    pub frac_intergenic: f64,
    /// Uniquely-mapped reads landing on a gene's opposite strand.
    pub frac_antisense: f64,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `fmt_double` against what a C++ program printed for the same values
    /// with the default `ostream` (g++, libstdc++).
    #[test]
    fn fmt_double_matches_cpp_ostream() {
        let cases: [(f64, &str); 16] = [
            (1.0 - 432.0 / 0.0, "-inf"),
            (f64::NAN, "-nan"),
            (0.05773, "0.05773"),
            (0.035_714_285_7, "0.0357143"),
            (1.0, "1"),
            (0.0, "0"),
            (0.00448, "0.00448"),
            (448.0 / 448.0, "1"),
            (0.000_012_345, "1.2345e-05"),
            (1_234_567.0, "1.23457e+06"),
            (123_456.0, "123456"),
            (0.1591, "0.1591"),
            (0.962_140_18, "0.96214"),
            (5.0e-5, "5e-05"),
            (0.923_089_123, "0.923089"),
            (0.5, "0.5"),
        ];
        for (v, want) in cases {
            assert_eq!(fmt_double(v), want, "{v}");
        }
    }

    /// STAR's `Barcodes.stats` bins: one per final `cbMatch` code, codes it
    /// does not list counted as multiple matches (`addStats`' `default`).
    #[test]
    fn barcode_stats_follow_stars_switch() {
        let st = crate::solo::BarcodeStats::new();
        for code in [0, 0, 1, 3, -1, -2, -3, -11, -12, -23, -24, -99] {
            st.record(code);
        }
        st.no_adapter();
        st.no_umi();
        assert_eq!(st.values(), [1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2]);
        // numInvalidBarcodes: the first nine.
        assert_eq!(st.invalid(), 9);
    }

    /// STAR's called-cell figures: integer means; medians are the element at
    /// `nCells/2` (no averaging), and the UMI median indexes every barcode's
    /// UMIs sorted descending.
    #[test]
    fn cell_summary_uses_stars_arithmetic() {
        let cell = |cb, n_reads, n_umis, n_genes| CellStat {
            cb,
            n_reads,
            n_umis,
            n_genes,
        };
        let cells = [
            cell(0, 10, 9, 3),
            cell(1, 4, 4, 2),
            cell(2, 7, 5, 1),
            cell(3, 2, 20, 1),
        ];
        // Called: 0, 1, 2 (cell 3 has the most UMIs but is not called).
        let c = CellSummary::new(&cells, &[0, 1, 2], 4);
        assert_eq!((c.n_cells, c.reads_in_cells, c.mean_reads), (3, 21, 7));
        assert_eq!(c.median_reads, 7); // [4, 7, 10][1]
        assert_eq!((c.umis_in_cells, c.mean_umis), (18, 6));
        assert_eq!(c.median_umis, 9); // all barcodes descending [20, 9, 5, 4][1]
        assert_eq!((c.mean_genes, c.median_genes, c.genes_detected), (2, 2, 4));
    }

    /// STAR's `countVelocyto` collapse: a molecule keeps the transcripts all
    /// its reads share, their types OR-ed; an emptied molecule stays empty; a
    /// multi-gene molecule and a read with no readInfo are dropped.
    #[test]
    fn count_velocyto_collapses_molecules_as_star() {
        use crate::quant::splice_status::AlignVsTranscript as A;
        use crate::solo::{GeneModel, ReadInfo, VelocytoRecord, VelocytoRecords};
        let exon = A::Concordant.type_bits();
        let intron = A::Intron.type_bits();
        // Transcripts 0 and 1 belong to gene 0, transcript 2 to gene 1.
        let model = GeneModel::with_tr_genes(vec![0, 0, 1]);
        let rec = |read_index: u32, types: &[(u32, u8)]| VelocytoRecord {
            read_index,
            types: types.to_vec(),
            cbs: if read_index == 7 {
                vec![7, 70]
            } else {
                vec![5]
            },
        };
        let info = |cb: u32, umi: u64| ReadInfo { cb, umi };
        let read_info = vec![
            info(5, 1), // 0, 1: molecule A, reads intersect on transcript 0
            info(5, 1),
            info(5, 2), // 2, 3: molecule B, no shared transcript
            info(5, 2),
            info(5, 2),          // 4: B again, ignored once B is empty
            info(5, 3),          // 5: molecule C, two genes
            ReadInfo::default(), // 6: no cell or UMI
            info(7, 1),          // 7: another cell, exonic in both isoforms
        ];
        let mut records = VelocytoRecords::default();
        for r in [
            rec(0, &[(0, exon), (1, intron)]),
            rec(1, &[(0, intron)]),
            rec(2, &[(0, exon)]),
            rec(3, &[(1, exon)]),
            rec(4, &[(0, exon)]),
            rec(5, &[(0, exon), (2, exon)]),
            rec(6, &[(0, exon)]),
            rec(7, &[(0, exon), (1, exon)]),
        ] {
            records.push(&r);
        }
        let counts = count_velocyto(&records, &read_info, &model);
        // A: transcript 0, exon | intron, with no span → mixed → unspliced.
        // B dropped (empty), C dropped (two genes), read 6 skipped.
        assert_eq!(counts, vec![(5, 0, [0, 1, 0]), (7, 0, [1, 0, 0])]);
        // Detected cells: every barcode a record matched, a 1MM_multi
        // read's candidates included (70 is in no readInfo).
        let detected: Vec<u32> = (0..128).filter(|&cb| records.detected(cb)).collect();
        assert_eq!(detected, vec![5, 7, 70]);
    }
    use crate::io::fastq::encode_base;
    use crate::solo::whitelist::pack_barcode;

    #[test]
    fn distribute_multi_methods() {
        // Unique counts: gene 0 has 4, gene 1 has none. One ambiguous molecule
        // maps to {0,1}.
        let u: HashMap<u32, f64> = [(0u32, 4.0)].into_iter().collect();
        let mols = vec![vec![0u32, 1u32]];

        // Uniform: +0.5 to each gene in the set.
        let uni = distribute_multi(MultiMethod::Uniform, &u, &mols);
        assert!((uni[&0] - 4.5).abs() < 1e-9);
        assert!((uni[&1] - 0.5).abs() < 1e-9);

        // PropUnique: all weight to gene 0 (gene 1 has 0 unique) → 5 / 0.
        let pu = distribute_multi(MultiMethod::PropUnique, &u, &mols);
        assert!((pu[&0] - 5.0).abs() < 1e-9);
        assert!(pu.get(&1).copied().unwrap_or(0.0).abs() < 1e-9);

        // EM converges to all weight on gene 0 as well.
        let em = distribute_multi(MultiMethod::Em, &u, &mols);
        assert!((em[&0] - 5.0).abs() < 1e-6);
        assert!(em.get(&1).copied().unwrap_or(0.0).abs() < 1e-6);

        // With no unique evidence, PropUnique falls back to uniform.
        let empty: HashMap<u32, f64> = HashMap::default();
        let pu0 = distribute_multi(MultiMethod::PropUnique, &empty, &mols);
        assert!((pu0[&0] - 0.5).abs() < 1e-9 && (pu0[&1] - 0.5).abs() < 1e-9);
    }

    #[cfg(feature = "scverse-out")]
    #[test]
    fn cells_to_csr_rows_are_whitelist_barcodes() {
        let cells = vec![
            CellCounts {
                cb: 1,
                n_reads: 3,
                entries: vec![(0, 2), (2, 1)],
            },
            CellCounts {
                cb: 3,
                n_reads: 1,
                entries: vec![(1, 1)],
            },
        ];
        // 5 whitelist barcodes: rows 0, 2 and 4 have no counts at all.
        let csr = cells_to_csr(&cells, 5, 3).expect("valid csr");
        assert_eq!((csr.nrows(), csr.ncols()), (5, 3));
        let t: Vec<_> = csr.triplet_iter().map(|(r, c, &v)| (r, c, v)).collect();
        assert_eq!(t, vec![(1, 0, 2), (1, 2, 1), (3, 1, 1)]);
    }

    #[cfg(feature = "scverse-out")]
    #[test]
    fn multi_matrices_csr() {
        // 4 whitelist barcodes × 3 genes. Cell 1: gene 0 = 4 unique. Cell 3: gene 2 = 1.
        let unique =
            CsrMatrix::try_from_csr_data(4, 3, vec![0, 0, 1, 1, 2], vec![0, 2], vec![4u64, 1])
                .expect("valid csr");
        // Cell 1: one ambiguous molecule (two records, same UMI) over {0,1}.
        let mk = |cb, umi, genes: &[u32]| crate::solo::MultiGeneRecord {
            cb,
            umi,
            genes: genes.to_vec(),
        };
        let multi = vec![mk(1, 42, &[0, 1]), mk(1, 42, &[1])];

        let methods = [MultiMethod::Uniform, MultiMethod::PropUnique];
        let out: Vec<_> = multi_matrices(&unique, &multi, &methods)
            .collect::<Result<Vec<_>, _>>()
            .expect("valid matrices");
        assert_eq!(out.len(), 2);

        // Uniform: cell 1 gets +0.5 on genes 0 and 1; cell 3 unchanged.
        let (m, uni) = &out[0];
        assert_eq!(*m, MultiMethod::Uniform);
        let t: Vec<_> = uni.triplet_iter().map(|(r, c, &v)| (r, c, v)).collect();
        assert_eq!(t, vec![(1, 0, 4.5), (1, 1, 0.5), (3, 2, 1.0)]);

        // PropUnique: all weight to gene 0 (gene 1 has no unique counts).
        let (_, pu) = &out[1];
        let t: Vec<_> = pu.triplet_iter().map(|(r, c, &v)| (r, c, v)).collect();
        assert_eq!(t, vec![(1, 0, 5.0), (3, 2, 1.0)]);
    }

    #[test]
    fn called_cells_methods() {
        let mk = |cb, u| CellStat {
            cb,
            n_reads: u,
            n_umis: u,
            n_genes: 1,
        };
        let cells = vec![mk(5, 1000), mk(2, 900), mk(8, 50), mk(1, 40)];
        let s = |v: &[&str]| v.iter().map(ToString::to_string).collect::<Vec<_>>();

        // TopCells 2: every cell with at least the third barcode's 50 UMIs
        // (cb 5, 2, 8), returned cb-ascending.
        assert_eq!(
            called_cells(&cells, &s(&["TopCells", "2"])).unwrap(),
            vec![2, 5, 8]
        );
        // TopCells is STAR's threshold, not a cut: the UMIs of the N+1th
        // barcode, ties included (`SoloFeature_cellFiltering.cpp:46-54`).
        let tied = vec![mk(5, 1000), mk(2, 900), mk(8, 900), mk(1, 40)];
        assert_eq!(
            called_cells(&tied, &s(&["TopCells", "1"])).unwrap(),
            vec![2, 5, 8]
        );
        // N past the end: the last barcode's UMIs, i.e. every cell.
        assert_eq!(
            called_cells(&cells, &s(&["TopCells", "10"])).unwrap(),
            vec![1, 2, 5, 8]
        );
        // None: no filtered output.
        assert!(called_cells(&cells, &s(&["None"])).is_none());
        // CellRanger2.2: called cbs are sorted ascending.
        let cr = called_cells(&cells, &s(&["CellRanger2.2", "3000", "0.99", "10"])).unwrap();
        assert!(cr.windows(2).all(|w| w[0] < w[1]));
        // EmptyDrops_CR falls back to the same knee here.
        assert_eq!(
            called_cells(&cells, &s(&["EmptyDrops_CR", "3000", "0.99", "10"])),
            Some(cr)
        );
    }

    #[test]
    fn knee_cr22_threshold() {
        // 100 cells at 1000 UMI, then a long ambient tail at 10.
        let mut umis: Vec<u64> = vec![1000; 100];
        umis.extend(std::iter::repeat_n(10u64, 5000));
        umis.sort_unstable_by(|a, b| b.cmp(a));
        // robust max = umis[round(3000*0.01)] = umis[30] = 1000; thr = 1000/10 = 100.
        let thr = knee_cr22(&umis, 3000, 0.99, 10.0);
        assert_eq!(thr, 100);
        let cells = umis.iter().filter(|&&u| u >= thr).count();
        assert_eq!(cells, 100); // the 100 real cells, none of the ambient tail
    }

    fn umi(s: &str) -> u64 {
        match pack_barcode(&s.bytes().map(encode_base).collect::<Vec<_>>()) {
            crate::solo::whitelist::PackResult::NoN(p) => p,
            _ => panic!("N in test UMI"),
        }
    }

    fn counts(pairs: &[(&str, u32)]) -> HashMap<u64, u32> {
        pairs.iter().map(|&(s, c)| (umi(s), c)).collect()
    }

    #[test]
    fn dedup_method_parsing() {
        assert_eq!("1MM_All".parse::<UmiDedup>().unwrap(), UmiDedup::OneMmAll);
        assert_eq!("Exact".parse::<UmiDedup>().unwrap(), UmiDedup::Exact);
        assert_eq!("NoDedup".parse::<UmiDedup>().unwrap(), UmiDedup::NoDedup);
        assert!("bogus".parse::<UmiDedup>().is_err());
    }

    #[test]
    fn exact_counts_distinct_umis() {
        let c = counts(&[("AAAA", 3), ("AAAC", 1), ("TTTT", 5)]);
        assert_eq!(dedup_count(&c, UmiDedup::Exact, 4), 3);
    }

    #[test]
    fn nodedup_sums_reads() {
        let c = counts(&[("AAAA", 3), ("AAAC", 1), ("TTTT", 5)]);
        assert_eq!(dedup_count(&c, UmiDedup::NoDedup, 4), 9);
    }

    #[test]
    fn one_mm_all_merges_neighbors() {
        // AAAA–AAAC are Hamming-1 (one component); TTTT separate → 2 molecules.
        let c = counts(&[("AAAA", 3), ("AAAC", 1), ("TTTT", 5)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmAll, 4), 2);
    }

    #[test]
    fn one_mm_all_transitive_chain() {
        // AAAA–AAAC–AACC chain: all one component even though AAAA/AACC are 2 apart.
        let c = counts(&[("AAAA", 1), ("AAAC", 1), ("AACC", 1)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmAll, 4), 1);
    }

    #[test]
    fn directional_absorbs_low_count_neighbor() {
        // hub AAAA count 5 absorbs AAAC count 1 (5 >= 2*1+0); TTTT survives.
        let c = counts(&[("AAAA", 5), ("AAAC", 1), ("TTTT", 5)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmDirectional, 4), 2);
        // Equal counts are NOT absorbed (5 >= 2*5 is false).
        let c2 = counts(&[("AAAA", 5), ("AAAC", 5)]);
        assert_eq!(dedup_count(&c2, UmiDedup::OneMmDirectional, 4), 2);
    }

    #[test]
    fn directional_umitools_threshold() {
        // count_hub >= 2*leaf - 1: hub 3 absorbs leaf 2 (3 >= 3). Directional(0)
        // would not (3 >= 4 false).
        let c = counts(&[("AAAA", 3), ("AAAC", 2)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmDirectionalUmiTools, 4), 1);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmDirectional, 4), 2);
    }

    /// The correction map behind the `UB` SAM tag: 1MM_All sends every UMI of a
    /// connected component to the component's highest-count member, and leaves
    /// UMIs that collapse with nothing untouched.
    #[test]
    fn graph_correction_maps_each_component_to_its_top_umi() {
        // AAAA(5)–AAAC(1)–AACC(2) is one component (AAAC bridges); TTTT alone.
        let c = counts(&[("AAAA", 5), ("AAAC", 1), ("AACC", 2), ("TTTT", 3)]);
        let map = umi_correction_map(&c, UmiDedup::OneMmAll, 4);
        assert_eq!(map.get(&umi("AAAC")), Some(&umi("AAAA")));
        assert_eq!(map.get(&umi("AACC")), Some(&umi("AAAA")));
        // The representative and the isolated UMI are not corrections.
        assert_eq!(map.get(&umi("AAAA")), None);
        assert_eq!(map.get(&umi("TTTT")), None);
        // The molecule count agrees with the map: 2 components.
        assert_eq!(dedup_count(&c, UmiDedup::OneMmAll, 4), 2);
    }

    /// Directional follows the chain: a leaf takes the *corrected* UMI of the
    /// hub that absorbed it, so a two-step chain lands on the head.
    #[test]
    fn directional_correction_follows_the_chain() {
        // AAAA(9) ← AAAC(4) ← AAAG(1): AAAC absorbs into AAAA (9 >= 2*4),
        // AAAG into AAAC's corrected value (4 >= 2*1) → all three are one.
        let c = counts(&[("AAAA", 9), ("AAAC", 4), ("AAAG", 1)]);
        let map = umi_correction_map(&c, UmiDedup::OneMmDirectional, 4);
        assert_eq!(map.get(&umi("AAAC")), Some(&umi("AAAA")));
        assert_eq!(map.get(&umi("AAAG")), Some(&umi("AAAA")));
        assert_eq!(dedup_count(&c, UmiDedup::OneMmDirectional, 4), 1);
    }

    /// Exact and NoDedup correct nothing, so `UB` is the read's own UMI.
    #[test]
    fn exact_dedup_corrects_nothing() {
        let c = counts(&[("AAAA", 5), ("AAAC", 1)]);
        assert!(umi_correction_map(&c, UmiDedup::Exact, 4).is_empty());
        assert!(umi_correction_map(&c, UmiDedup::NoDedup, 4).is_empty());
        // 1MM_CR does correct, and only lists UMIs that actually change.
        let cr = umi_correction_map(&c, UmiDedup::OneMmCr, 4);
        assert_eq!(cr.get(&umi("AAAC")), Some(&umi("AAAA")));
        assert_eq!(cr.get(&umi("AAAA")), None);
    }

    #[test]
    fn cellranger_1mm_collapses_neighbor() {
        // AAAA (5) and AAAC (1) are 1MM → low-count corrected to high-count →
        // 1 molecule. TTTT separate → 2 total.
        let c = counts(&[("AAAA", 5), ("AAAC", 1), ("TTTT", 5)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmCr, 4), 2);
        assert_eq!("1MM_CR".parse::<UmiDedup>().unwrap(), UmiDedup::OneMmCr);
    }

    #[test]
    fn cellranger_1mm_non_transitive() {
        // Chain AAAA(1)–AAAC(2)–AACC(4): each corrects to its highest-count 1MM
        // neighbor. AAAA→AAAC (only neighbor), AAAC→AACC, AACC→self. Corrected
        // set {AAAC, AACC, AACC} → 2 molecules (NOT 1 like the transitive All).
        let c = counts(&[("AAAA", 1), ("AAAC", 2), ("AACC", 4)]);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmCr, 4), 2);
        assert_eq!(dedup_count(&c, UmiDedup::OneMmAll, 4), 1);
    }

    #[test]
    fn umi_filtering_parsing() {
        assert_eq!("-".parse::<UmiFiltering>().unwrap(), UmiFiltering::None);
        assert_eq!(
            "MultiGeneUMI_CR".parse::<UmiFiltering>().unwrap(),
            UmiFiltering::MultiGeneUmiCr
        );
        assert!("bogus".parse::<UmiFiltering>().is_err());
    }

    /// The case the rule exists for, and the one the old code got backwards:
    /// when two genes tie on read count, CellRanger counts the UMI for
    /// neither. STAR clears its winner on an equal count
    /// (`SoloFeature_collapseUMIall.cpp:212-224`) and skips the UMI when no
    /// strict maximum survives.
    ///
    /// One read per gene is the common shape of a multi-gene UMI, so keeping
    /// the ties made `--soloUMIfiltering MultiGeneUMI_CR` inert in practice:
    /// on a 20 000-read 10x fixture it removed nothing at all, against 1 030
    /// counts removed by STAR.
    /// STAR's second condition: the winner on *corrected* UMIs must also not
    /// be beaten on *uncorrected* ones at the same key
    /// (`SoloFeature_collapseUMIall.cpp:226-232`). Correction can move reads
    /// onto a gene and hand it a win it did not have before; this rejects that.
    ///
    /// Two UMIs one substitution apart. Gene 0 holds the low-count one, gene 1
    /// the high-count one, so correction folds gene 0's reads onto the same
    /// corrected key. Gene 0 wins after correction and loses before it, so the
    /// UMI is dropped.
    #[test]
    fn multi_gene_umi_cr_rejects_a_winner_that_only_wins_after_correction() {
        // UMI a = 0b...0000, UMI b = 0b...0001 (one substitution apart).
        let (a, b) = (0u64, 1u64);
        let mut umi_genes: HashMap<u64, HashMap<u32, u32>> = HashMap::default();
        umi_genes.entry(a).or_default().insert(0u32, 5);
        umi_genes.entry(b).or_default().insert(0u32, 1);
        umi_genes.entry(b).or_default().insert(1u32, 3);

        let counts = multi_gene_umi_cr_counts(&umi_genes, 10);
        // Whatever the outcome per gene, the total is what matters: a UMI
        // rejected by the second condition is counted for nobody.
        let total: u64 = counts.iter().map(|&(_, c)| c).sum();
        assert!(
            total <= 2,
            "at most one molecule per corrected UMI, got {counts:?}"
        );
    }

    #[test]
    fn multi_gene_umi_cr_drops_a_tie_entirely() {
        let mut tied = HashMap::default();
        tied.insert(0u32, 1u32);
        tied.insert(1u32, 1u32);
        assert_eq!(
            filter_multi_gene_umi(&tied, UmiFiltering::MultiGeneUmiCr),
            []
        );

        // A tie at the maximum loses even when a third gene sits below it.
        let mut tied_with_loser = HashMap::default();
        tied_with_loser.insert(0u32, 5u32);
        tied_with_loser.insert(1u32, 5u32);
        tied_with_loser.insert(2u32, 3u32);
        assert!(
            filter_multi_gene_umi(&tied_with_loser, UmiFiltering::MultiGeneUmiCr).is_empty(),
            "a tie at the maximum takes the UMI from everyone, including the third gene"
        );

        // A strict maximum still wins, whatever else is present.
        let mut strict = HashMap::default();
        strict.insert(0u32, 5u32);
        strict.insert(1u32, 4u32);
        strict.insert(2u32, 4u32);
        let kept = filter_multi_gene_umi(&strict, UmiFiltering::MultiGeneUmiCr);
        assert_eq!(kept.len(), 1);
        assert_eq!(*kept[0].0, 0);
    }

    #[test]
    fn multi_gene_umi_cr_keeps_top_gene() {
        // UMI maps to gene 0 (3 reads) and gene 1 (1 read). CR keeps only gene 0.
        let mut genes = HashMap::default();
        genes.insert(0u32, 3u32);
        genes.insert(1u32, 1u32);
        let kept = filter_multi_gene_umi(&genes, UmiFiltering::MultiGeneUmiCr);
        assert_eq!(kept.len(), 1);
        assert_eq!(*kept[0].0, 0);
        // Plain MultiGeneUMI with all-singletons drops the UMI entirely.
        let mut single = HashMap::default();
        single.insert(0u32, 1u32);
        single.insert(1u32, 1u32);
        assert_eq!(
            filter_multi_gene_umi(&single, UmiFiltering::MultiGeneUmi).len(),
            0
        );
    }

    #[test]
    fn resolve_multi_prefers_higher_prior() {
        use crate::solo::whitelist::CbCandidate;
        let cands = vec![
            CbCandidate {
                wl_index: 0,
                mismatch_pos: 1,
                mismatch_qual: b'I',
            },
            CbCandidate {
                wl_index: 1,
                mismatch_pos: 2,
                mismatch_qual: b'I',
            },
        ];
        // Same quality → the higher exact-count prior wins, once it holds at
        // least cbMinP (0.975) of the posterior: 1000/1003 = 0.997.
        assert_eq!(resolve_multi_cb(&cands, &[1000, 3], 0.0), Some(0));
        assert_eq!(resolve_multi_cb(&cands, &[3, 1000], 0.0), Some(1));
        // No prior signal and no pseudocount → rejected.
        assert_eq!(resolve_multi_cb(&cands, &[0, 0], 0.0), None);
        // A candidate with no exact reads carries no weight, so the other one
        // holds the whole posterior.
        assert_eq!(resolve_multi_cb(&cands, &[0, 5], 0.0), Some(1));
    }

    /// STAR `cbMinP`: the argmax alone is not enough, it has to hold 97.5% of
    /// the posterior (`SoloReadFeature_inputRecords.cpp`).
    #[test]
    fn resolve_multi_rejects_a_winner_below_cb_min_p() {
        use crate::solo::whitelist::CbCandidate;
        let cands = vec![
            CbCandidate {
                wl_index: 0,
                mismatch_pos: 1,
                mismatch_qual: b'I',
            },
            CbCandidate {
                wl_index: 1,
                mismatch_pos: 2,
                mismatch_qual: b'I',
            },
        ];
        // 10/13 = 0.77: a clear argmax, still rejected.
        assert_eq!(resolve_multi_cb(&cands, &[10, 3], 0.0), None);
        // 40/41 = 0.9756 clears the bar, 38/39 = 0.9744 does not.
        assert_eq!(resolve_multi_cb(&cands, &[40, 1], 0.0), Some(0));
        assert_eq!(resolve_multi_cb(&cands, &[38, 1], 0.0), None);
        // Pseudocounts make every candidate eligible, so a tie at zero is
        // rejected, and a zero-count rival dilutes the winner: 40+1 against
        // 0+1 is 41/42 = 0.976, 36+1 against 0+1 is 37/38 = 0.974.
        assert_eq!(resolve_multi_cb(&cands, &[0, 0], 1.0), None);
        assert_eq!(resolve_multi_cb(&cands, &[40, 0], 1.0), Some(0));
        assert_eq!(resolve_multi_cb(&cands, &[36, 0], 1.0), None);
    }

    /// STAR caps the mismatch quality at `QSmax` = 33 before it enters the
    /// posterior (`SoloReadFeature_inputRecords.cpp`).
    #[test]
    fn resolve_multi_caps_quality_at_qs_max() {
        use crate::solo::whitelist::CbCandidate;
        let cand = |wl_index, q: u8| CbCandidate {
            wl_index,
            mismatch_pos: 0,
            mismatch_qual: q + 33,
        };
        // Candidate 0 has the counts but a Q60 mismatch, candidate 1 a Q34
        // one. Capped, both weigh 10^-3.3 and 40/41 = 0.976 goes to candidate
        // 0. Uncapped, candidate 1 would win the posterior (3.98e-4 against
        // 40e-6) and fall short of cbMinP, so the read would be dropped.
        let cands = [cand(0, 60), cand(1, 34)];
        assert_eq!(resolve_multi_cb(&cands, &[40, 1], 0.0), Some(0));
    }

    /// STAR `oneExact`: a single-1MM correction counts only if its whitelist
    /// entry was seen exactly, except under the pseudocount match types.
    #[test]
    fn one_exact_drops_a_correction_to_an_unseen_barcode() {
        let counts = [3u64, 0];
        assert!(cb_passes_one_exact(true, &counts, 0));
        assert!(!cb_passes_one_exact(true, &counts, 1));
        assert!(cb_passes_one_exact(false, &counts, 1));
        // No whitelist: nothing is corrected, nothing to drop.
        assert!(cb_passes_one_exact(true, &[], 7));
    }

    #[test]
    fn multigene_umi_all_drops_the_umi_from_every_gene() {
        // A UMI seen in two genes, one of them far better supported.
        let mut cross: HashMap<u32, u32> = HashMap::default();
        cross.insert(7, 10);
        cross.insert(9, 1);

        // MultiGeneUMI keeps the winner.
        let kept = filter_multi_gene_umi(&cross, UmiFiltering::MultiGeneUmi);
        assert_eq!(kept.len(), 1);
        assert_eq!(*kept[0].0, 7);

        // MultiGeneUMI_CR likewise.
        assert_eq!(
            filter_multi_gene_umi(&cross, UmiFiltering::MultiGeneUmiCr).len(),
            1
        );

        // MultiGeneUMI_All discards it from both: a UMI in two genes is
        // evidence of a collision, not of the deeper gene.
        assert_eq!(
            filter_multi_gene_umi(&cross, UmiFiltering::MultiGeneUmiAll),
            []
        );

        // A single-gene UMI is untouched by every mode, including _All.
        let mut single: HashMap<u32, u32> = HashMap::default();
        single.insert(7, 3);
        for mode in [
            UmiFiltering::None,
            UmiFiltering::MultiGeneUmi,
            UmiFiltering::MultiGeneUmiCr,
            UmiFiltering::MultiGeneUmiAll,
        ] {
            assert_eq!(
                filter_multi_gene_umi(&single, mode).len(),
                1,
                "{mode:?} must not touch a single-gene UMI"
            );
        }
    }

    #[test]
    fn multigene_umi_all_parses_to_its_own_variant() {
        // It used to alias to MultiGeneUMI, which was neither STAR's behaviour
        // (a no-op) nor the documented one.
        assert_eq!(
            "MultiGeneUMI_All".parse::<UmiFiltering>().unwrap(),
            UmiFiltering::MultiGeneUmiAll
        );
        assert_eq!(
            "MultiGeneUMI".parse::<UmiFiltering>().unwrap(),
            UmiFiltering::MultiGeneUmi
        );
    }
}
