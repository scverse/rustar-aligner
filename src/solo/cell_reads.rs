//! `--soloCellReadStats Standard`: the per-cell-barcode read summary STARsolo
//! writes as `Solo.out/<feature>/CellReads.stats` for `Gene` and `GeneFull`.
//!
//! One row per cell barcode, fifteen counters describing what happened to the
//! reads carrying it, plus the per-cell UMI and gene totals; reads whose
//! barcode did not resolve are summed into one `CBnotInPasslist` row. This
//! follows STAR's flow:
//!
//! - each feature sets its own flags per read (`SoloReadFeature_record.cpp:24-64`):
//!   `genomeU`/`genomeM` and `mito` from the read's alignments (none for an
//!   unmapped read), `featureU`/`featureM` from the number of genes the feature
//!   gives it, and `exonic` for `Gene` when that number is not 0
//!   (`Transcriptome_classifyAlign.cpp:262`). `GeneFull` sets no region flag
//!   (`Transcriptome_geneFullAlignOverlap.cpp:9`), and neither sets the three
//!   others;
//! - a read with no barcode match or a rejected UMI goes to `CBnotInPasslist`
//!   at once (`:55-63`); the rest are resolved when counting
//!   (`SoloReadFeature_inputRecords.cpp:31-152`): a 1MM correction that
//!   `oneExact` rejects, or a 1MM_multi barcode the posterior cannot pick, goes
//!   to `CBnotInPasslist` too, and `countedU`/`countedM` mark a read whose
//!   feature record was counted for its cell;
//! - rows are written by walking STAR's libstdc++ `unordered_map`, reserved
//!   for 1.5 times the cells with a feature record (`SoloFeature_countCBgeneUMI.cpp:42`)
//!   and filled in read order ([`crate::solo::libstdcxx_hash`]).

use crate::solo::libstdcxx_hash::StdUnorderedKeys;
use crate::solo::whitelist::CbCandidate;
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};
use std::fmt::Write as _;

/// STAR's `SoloReadFlagClass` bits (`SoloCommon.h:32`), one per column.
pub mod bit {
    pub const CB_MATCH: u16 = 1 << 0;
    pub const CB_PERFECT: u16 = 1 << 1;
    pub const CB_MM_UNIQUE: u16 = 1 << 2;
    pub const CB_MM_MULTIPLE: u16 = 1 << 3;
    pub const GENOME_U: u16 = 1 << 4;
    pub const GENOME_M: u16 = 1 << 5;
    pub const FEATURE_U: u16 = 1 << 6;
    pub const FEATURE_M: u16 = 1 << 7;
    pub const EXONIC: u16 = 1 << 8;
    pub const MITO: u16 = 1 << 12;
    pub const COUNTED_U: u16 = 1 << 13;
    pub const COUNTED_M: u16 = 1 << 14;
    /// Not a column: the feature wrote a count record for the read (STAR's
    /// `nFeat > 0`, a unique gene or, with `--soloMultiMappers`, several).
    pub const RECORDED: u16 = 1 << 15;
}

/// How one read's barcode matched the whitelist, as STAR's `cbMatch`.
#[derive(Debug, Clone)]
pub enum CbEvent {
    /// `cbMatch < 0`: no match, `N` in the barcode, or a rejected UMI.
    NoCb,
    Exact(u32),
    Corrected(u32),
    Multi(Vec<CbCandidate>),
}

/// One read for `CellReads.stats`: its barcode and each feature's flags.
#[derive(Debug, Clone)]
pub struct CellReadEvent {
    pub cb: CbEvent,
    /// Per feature, the [`bit`]s set while recording the read.
    pub flags: Vec<u16>,
}

/// The columns STAR writes, `CB` and the four totals aside.
const N_BITS: usize = 15;
type Counts = [u64; N_BITS];

fn fold(v: &mut Counts, flags: u16) {
    for (i, c) in v.iter_mut().enumerate() {
        *c += u64::from(flags >> i & 1);
    }
}

/// One feature's accumulator.
#[derive(Debug, Default, Clone)]
struct FeatureStats {
    cells: HashMap<u32, Counts>,
    /// Each cell's first read, for the hash map's insertion order.
    first: HashMap<u32, u64>,
    no_cb: Counts,
    /// 1MM corrections, by cell: `oneExact` decides at the end.
    corrected: HashMap<u32, (u64, Counts)>,
    /// 1MM_multi reads, resolved at the end.
    multi: Vec<(u64, Vec<CbCandidate>, u16)>,
    /// STAR's `nCB`: barcodes a feature record was written for, every
    /// candidate of a 1MM_multi read included.
    recorded_cbs: HashSet<u32>,
}

impl FeatureStats {
    fn add_cell(&mut self, seq: u64, cb: u32, flags: u16) {
        self.first.entry(cb).or_insert(seq);
        fold(self.cells.entry(cb).or_insert([0; N_BITS]), flags);
    }
}

/// `countedU`/`countedM` for a read counted for its cell
/// (`SoloReadFeature_inputRecords.cpp:131-137`).
fn counted(flags: u16) -> u16 {
    if flags & bit::RECORDED == 0 {
        return 0;
    }
    (if flags & bit::FEATURE_U != 0 {
        bit::COUNTED_U
    } else {
        0
    }) | (if flags & bit::FEATURE_M != 0 {
        bit::COUNTED_M
    } else {
        0
    })
}

/// The accumulator behind every feature's `CellReads.stats`, fed in read order.
#[derive(Debug, Default, Clone)]
pub struct CellReadStats {
    features: Vec<FeatureStats>,
    seq: u64,
}

/// How [`CellReadStats::render`] resolves the deferred barcodes, as the
/// matrix does.
pub struct CbResolve<'a> {
    pub exact_counts: &'a [u64],
    pub one_exact: bool,
    pub resolve_multi: &'a dyn Fn(&[CbCandidate]) -> Option<u32>,
}

impl CellReadStats {
    pub fn new(n_features: usize) -> Self {
        Self {
            features: vec![FeatureStats::default(); n_features],
            seq: 0,
        }
    }

    /// Record one read; call in input order.
    pub fn add(&mut self, ev: &CellReadEvent) {
        let seq = self.seq;
        self.seq += 1;
        for (fs, &flags) in self.features.iter_mut().zip(&ev.flags) {
            let flags = flags | bit::CB_MATCH;
            if flags & bit::RECORDED != 0 {
                match &ev.cb {
                    CbEvent::Exact(cb) | CbEvent::Corrected(cb) => {
                        fs.recorded_cbs.insert(*cb);
                    }
                    CbEvent::Multi(c) => fs.recorded_cbs.extend(c.iter().map(|c| c.wl_index)),
                    CbEvent::NoCb => {}
                }
            }
            match &ev.cb {
                CbEvent::NoCb => fold(&mut fs.no_cb, flags),
                CbEvent::Exact(cb) => {
                    fs.add_cell(seq, *cb, flags | bit::CB_PERFECT | counted(flags));
                }
                CbEvent::Corrected(cb) => {
                    let e = fs.corrected.entry(*cb).or_insert((seq, [0; N_BITS]));
                    fold(&mut e.1, flags | bit::CB_MM_UNIQUE | counted(flags));
                }
                CbEvent::Multi(c) => fs.multi.push((seq, c.clone(), flags)),
            }
        }
    }

    /// Render feature `fi`'s file. `umi_gene` gives each cell with a feature
    /// record its `(nUMIunique, nGenesUnique)`; `multi`, with
    /// `--soloMultiMappers`, its `(nUMImulti, nGenesMulti)`. `barcode_of`
    /// renders a whitelist index.
    pub fn render(
        &self,
        fi: usize,
        barcode_of: impl Fn(u32) -> String,
        resolve: &CbResolve,
        umi_gene: &HashMap<u32, (u64, u32)>,
        multi: Option<&HashMap<u32, (f64, u32)>>,
    ) -> String {
        let mut fs = self.features[fi].clone();
        let mut corrected: Vec<_> = std::mem::take(&mut fs.corrected).into_iter().collect();
        corrected.sort_unstable_by_key(|&(cb, _)| cb);
        for (cb, (seq, counts)) in corrected {
            let pass = crate::solo::count::cb_passes_one_exact(
                resolve.one_exact,
                resolve.exact_counts,
                cb,
            );
            let target = if pass {
                fs.first
                    .entry(cb)
                    .and_modify(|s| *s = (*s).min(seq))
                    .or_insert(seq);
                fs.cells.entry(cb).or_insert([0; N_BITS])
            } else {
                &mut fs.no_cb
            };
            for (i, (a, b)) in target.iter_mut().zip(counts).enumerate() {
                // A rejected correction keeps neither `cbMMunique` nor `counted*`.
                if pass || ![2, 13, 14].contains(&i) {
                    *a += b;
                }
            }
        }
        for (seq, cands, flags) in std::mem::take(&mut fs.multi) {
            match (resolve.resolve_multi)(&cands) {
                Some(cb) => {
                    fs.first
                        .entry(cb)
                        .and_modify(|s| *s = (*s).min(seq))
                        .or_insert(seq);
                    fold(
                        fs.cells.entry(cb).or_insert([0; N_BITS]),
                        flags | bit::CB_MM_MULTIPLE | counted(flags),
                    );
                }
                None => fold(&mut fs.no_cb, flags),
            }
        }

        let mut s = String::from(
            "CB\tcbMatch\tcbPerfect\tcbMMunique\tcbMMmultiple\tgenomeU\tgenomeM\tfeatureU\t\
             featureM\texonic\tintronic\texonicAS\tintronicAS\tmito\tcountedU\tcountedM\t\
             nUMIunique\tnGenesUnique\tnUMImulti\tnGenesMulti\n",
        );
        s.push_str("CBnotInPasslist");
        for v in &fs.no_cb {
            let _ = write!(s, "\t{v}");
        }
        s.push_str("\t0\t0\t0\t0\n");

        let mut order: Vec<(u64, u32)> = fs.first.iter().map(|(&cb, &seq)| (seq, cb)).collect();
        order.sort_unstable();
        let mut map = StdUnorderedKeys::new();
        map.reserve(fs.recorded_cbs.len() as u64 * 3 / 2);
        for (_, cb) in order {
            map.insert(u64::from(cb));
        }
        for cb in map.iter() {
            let cb = cb as u32;
            s.push_str(&barcode_of(cb));
            for v in &fs.cells[&cb] {
                let _ = write!(s, "\t{v}");
            }
            if !fs.recorded_cbs.contains(&cb) {
                // Not among STAR's `nCB` cells (`SoloFeature_statsOutput.cpp:108`).
                s.push_str("\t0\t0\t0\t0\n");
                continue;
            }
            let (n_umi, n_gene) = umi_gene.get(&cb).copied().unwrap_or((0, 0));
            let (m_umi, m_gene) = multi.map_or((String::from("0"), 0), |m| {
                let (u, g) = m.get(&cb).copied().unwrap_or((0.0, 0));
                (crate::solo::count::fmt_double(u), g)
            });
            let _ = writeln!(s, "\t{n_umi}\t{n_gene}\t{m_umi}\t{m_gene}");
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const UNIQUE: u16 = bit::GENOME_U | bit::FEATURE_U | bit::EXONIC | bit::RECORDED;

    fn ev(cb: CbEvent, flags: u16) -> CellReadEvent {
        CellReadEvent {
            cb,
            flags: vec![flags],
        }
    }

    fn render(
        st: &CellReadStats,
        exact: &[u64],
        multi: Option<&HashMap<u32, (f64, u32)>>,
    ) -> String {
        let pick = |c: &[CbCandidate]| c.first().map(|c| c.wl_index);
        let resolve = CbResolve {
            exact_counts: exact,
            one_exact: true,
            resolve_multi: &pick,
        };
        let umi_gene: HashMap<u32, (u64, u32)> = [(1, (17, 5))].into_iter().collect();
        st.render(0, |i| format!("CB{i}"), &resolve, &umi_gene, multi)
    }

    fn row<'a>(text: &'a str, cb: &str) -> Vec<&'a str> {
        text.lines()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|r| r[0] == cb)
            .unwrap()
    }

    /// STAR resolves barcodes when it counts: a 1MM correction to a barcode
    /// never seen exactly (`oneExact`) and an unresolved 1MM_multi barcode go
    /// to `CBnotInPasslist`, without `cbMM*` or `counted*`; a resolved one is
    /// `cbMMmultiple` and counted.
    #[test]
    fn barcodes_resolve_as_when_counting() {
        let mut st = CellReadStats::new(1);
        st.add(&ev(CbEvent::Exact(1), UNIQUE));
        st.add(&ev(CbEvent::Corrected(1), UNIQUE));
        st.add(&ev(CbEvent::Corrected(2), UNIQUE)); // 2 has no exact read
        let cand = |i| CbCandidate {
            wl_index: i,
            mismatch_pos: 0,
            mismatch_qual: b'I',
        };
        st.add(&ev(CbEvent::Multi(vec![cand(1), cand(3)]), UNIQUE));
        st.add(&ev(
            CbEvent::Multi(Vec::new()),
            bit::GENOME_M | bit::FEATURE_M,
        ));
        st.add(&ev(
            CbEvent::NoCb,
            bit::GENOME_U | bit::FEATURE_U | bit::EXONIC,
        ));
        let out = render(&st, &[0, 1, 0, 0], None);
        let cell = row(&out, "CB1");
        assert_eq!(
            &cell[1..5],
            ["3", "1", "1", "1"],
            "cbMatch, perfect, MMunique, MMmultiple"
        );
        assert_eq!(&cell[14..], ["3", "0", "17", "5", "0", "0"]);
        let no_cb = row(&out, "CBnotInPasslist");
        assert_eq!(&no_cb[1..9], ["3", "0", "0", "0", "2", "1", "2", "1"]);
        assert_eq!(&no_cb[14..16], ["0", "0"], "nothing counted");
        // nCB holds every candidate of a recorded 1MM_multi read: 1, 2, 3.
        assert_eq!(out.lines().count(), 3, "header, no-CB row, CB1");
    }

    /// Rows come out in libstdc++'s `unordered_map` order for keys inserted in
    /// read order after `reserve(nCB*3/2)`; with 2 cells that is 3 buckets
    /// (`_M_next_bkt(3)`), so 4 and 1 share bucket 1 and 4 is listed first.
    #[test]
    fn rows_follow_the_libstdcxx_map() {
        let mut st = CellReadStats::new(1);
        for cb in [1u32, 4] {
            st.add(&ev(CbEvent::Exact(cb), UNIQUE));
        }
        let out = render(&st, &[1; 5], None);
        let cbs: Vec<&str> = out
            .lines()
            .skip(2)
            .map(|l| l.split('\t').next().unwrap())
            .collect();
        assert_eq!(cbs, ["CB4", "CB1"]);
    }

    /// A cell no feature record went to prints zeros for all four totals; the
    /// multi totals print as STAR's `ostream << double`.
    #[test]
    fn totals_follow_the_cells_with_records() {
        let mut st = CellReadStats::new(1);
        st.add(&ev(CbEvent::Exact(1), UNIQUE));
        st.add(&ev(CbEvent::Exact(2), bit::GENOME_U));
        let multi: HashMap<u32, (f64, u32)> = [(1, (2.0 / 3.0, 2))].into_iter().collect();
        let out = render(&st, &[1; 3], Some(&multi));
        assert_eq!(&row(&out, "CB1")[16..], ["17", "5", "0.666667", "2"]);
        assert_eq!(&row(&out, "CB2")[16..], ["0", "0", "0", "0"]);
    }
}
